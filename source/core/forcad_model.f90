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
!! To study the same solid without editing it, declare
!! `real(rk), allocatable :: volumes(:)` and `real(rk) :: slope`.
!!
!! ```fortran
!! call design%design_sweep('Width',[10,20,30]*1.0_rk,'Solid',volumes)
!! call design%sensitivity('Width','Solid',slope)
!! ```
!!
!! Volumes are 1000, 4000, 9000 in cubic model units. At Width = 30
!! the local derivative is 600 in square model units. The samples use
!! the same constraint solver as an edit. They evaluate only paths
!! from the drivers to the requested results, leaving other consumers
!! (including meshes) alone. No sample is committed.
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
!! For an ordered edit give the result a new name and use it as the next
!! source. Arguments accept default integers, real(rk) and expressions.
!! For a vector with mixed expressions and constants, use a character
!! array. Angles default to radians and positions along knots use [0,1].
!!
!! ```fortran
!! call design%set_parameter('Rise','5 mm')
!! call design%move('Lifted','Profile',[character(4) :: '0','0','Rise'])
!! call design%loft('Body',[character(7) :: 'Profile','Lifted'])
!! call design%refine('Refined','Body',axis=1,parts=3,increase=1)
!! call design%split('Half','Refined',axis=2,at=0.5_rk,side='left')
!! ```
!!
!! A sketch is an open or closed polyline in local XY or XYZ. Use
!! `sketch_constraint` from `forcad`. Here the first vertex stays fixed
!! and the second follows a signed length along the local X direction.
!!
!! ```fortran
!! call design%sketch('Rail',reshape([0,5,0,1],[2,2]), &
!!     [sketch_constraint('fix',1),sketch_constraint('horizontal',1,2), &
!!      sketch_constraint('dx',1,2,driver=1)], ['Width'],frame_name='Seat')
!! ```
!!
!! A third column enables spatial constraints. This segment is 13 mm
!! long, with a 5 mm projection on local XY. Its height can vary freely
!! if the true distance constraint is removed.
!!
!! ```fortran
!! call design%sketch('Brace',reshape([0,3,0,4,0,10],[2,3]), &
!!     [sketch_constraint('fix',1),sketch_constraint('dx',1,2,driver=1), &
!!      sketch_constraint('distance_xy',1,2,driver=2),sketch_constraint('distance',1,2,driver=3)], &
!!     [3,5,13],frame_name='Seat')
!! ```
!!
!! Use get_curve for world geometry or get_sketch for local coordinates,
!! remaining degrees of freedom and redundant constraint indices. The
!! starting vertices select a solution branch for nonlinear constraints.
!! Conflicting constraints or failure to converge preserve the old result.
!!
!! To join two blocks, number their sides U-, U+, V-, V+, W-, W+.
!! Declare type(multipatch_connection) :: join(1) from forcad.
!!
!! ```fortran
!! call design%extrude('Upper','Top','5 mm')
!! call join(1)%set(1,6,2,5,continuity=0)
!! call design%assembly('Stack',['Solid','Upper'],join)
!! call design%mesh('Grid','Stack',counts=[4,8,2])
!! call design%move_control('Raised','Stack',5,[0,0,1],member='Solid')
!! call design%mesh('Sized','Raised',target_size='2 mm')
!! ```
!!
!! Use get_mesh for shared points, cell indices and resolved counts.
!! A failed join or mesh leaves every prior result at its last revision.
!! Reissue a selector with the same name to change the attachment. Detach
!! holds the last exact result, with downstream links still live.
!! write_design and read_design use native unformatted streams with the
!! same numerical representation. A prefix allows independent copies.
module forcad_model
    use, intrinsic :: iso_fortran_env, only: int64
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
    use fordebug, only: debug, debug_error
    use forcad_kinds, only: rk
    use forcad_parameters, only: name_index, expression, quantity, compile_expression, evaluate_expression, &
        length_scale, valid_parameter_name, replace_literal, remap_expression
    use forcad_utils, only: coordinate_frame, make_coordinate_frame
    use forcad_nurbs_curve, only: nurbs_curve
    use forcad_nurbs_surface, only: nurbs_surface
    use forcad_nurbs_volume, only: nurbs_volume
    use forcad_utils, only: fill_count_error, invalid_frame
    use forcad_nurbs_construction, only: extrude, geometry_pattern, linear_pattern, loft_matched_checked, fill_matched_checked
    use forcad_model_operations, only: geometry, dimension, control_layout, domain, valid_layout, check_input, build_primitive, &
        construct_profile, transform_shape, edit_shape, resolve_pattern, place_copy, &
        scalar, rectangle, circle, box, extrusion, end_face, work_frame, boundary, point, pattern, instance, &
        location, polyline, arc, cylinder, tube, revolution, sweeping, lofting, filling, fillet, chamfer, &
        translation, rotation, scaling, reflection, affine, refinement, insertion, subdivision, extraction, &
        section, control, weight, deformation, assembly, member_patch, meshing, sketch, sketch_edge, &
        build_sketch, select_sketch_edge, measure_geometry
    use forcad_model_sketch, only: sketch_constraint, sketch_layout, check_sketch, same_sketch
    use forcad_model_assemblies, only: same_joins, write_joins, read_joins, fits_stream, group_error
    use forcad_multipatch, only: connection_side, multipatch_connection
    use forcad_multipatch_curve, only: nurbs_multipatch_curve
    use forcad_multipatch_surface, only: nurbs_multipatch_surface
    use forcad_multipatch_volume, only: nurbs_multipatch_volume
    implicit none
    private
    public :: parametric_model, design_response, design_definition

    !> One scalar result of a parameter study. A name alone selects a
    !! parameter, length, area or volume. Use axis=1,2,3 for the world
    !! coordinates of a named point, or add vertex for a local sketch
    !! coordinate. Both indices start at one. Use ngauss for a fixed
    !! quadrature order per span and direction. Zero uses degree + 1.
    type :: design_response
        character(:), allocatable :: name
        integer :: axis=0, vertex=0, ngauss=0
    end type

    type :: argument
        character(:), allocatable :: text
        real(rk) :: number=0.0_rk
    end type

    !> Construction inputs for inspection or source generation. Geometry is
    !! copied only when explicitly requested for a detached reference.
    type :: design_definition
        integer :: op=0, source=0, frame_id=0, rank=0
        logical :: detached=.false.
        type(coordinate_frame) :: placement
        type(argument), allocatable :: inputs(:)
        ! Operation-specific selector (such as an instance or handle index)
        ! and the fixed placement options of a named pattern.
        integer :: selector=0
        type(geometry_pattern), allocatable :: pattern
    end type

    abstract interface
        logical function accept_definition(id,op,source,frame_id,arity,detached)
            implicit none
            integer, intent(in) :: id,op,source,frame_id,arity
            logical, intent(in) :: detached
        end function
    end interface

    character(*), parameter :: signature='ForCAD design 2'

    type :: id_list
        integer, allocatable :: ids(:)
        integer :: count=0
    contains
        procedure :: append
        procedure :: remove
    end type

    type :: definition
        integer :: op=scalar, source=0, selector=0, frame_id=0
        ! Operand order matters for lofts and sweeps, even with repeated inputs.
        integer, allocatable :: others(:)
        logical :: detached=.false.
        real(rk) :: parameters(3)=0
        type(geometry_pattern), allocatable :: placement
        ! Only an independently placed primitive or datum owns a fixed frame.
        type(coordinate_frame), allocatable :: frame
        type(multipatch_connection), allocatable :: joins(:)
        type(sketch_layout), allocatable :: layout
        type(expression), allocatable :: args(:)
        integer, allocatable :: parents(:)
    end type

    type :: node
        type(definition), allocatable :: rule, suspended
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
        real(rk) :: unit_scale=0.001_rk
        character(2) :: unit='mm'
        character(:), allocatable :: diagnostic_detail
    contains
        procedure :: id => model_id
        procedure :: definition_count
        procedure :: discard_appended, remove_parameter, restore_parameter
        procedure :: evaluate_inputs
        procedure :: name => model_name
        procedure :: dependencies
        procedure :: rename => rename_definition
        procedure :: detach
        procedure :: freeze_features, write_branch, branch_ids
        procedure :: get_definition, add_snapshot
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
        procedure :: get_parameter, read_parameter
        procedure :: set_value
        procedure, private :: sweep_single, sweep_table, sensitivity_single, sensitivity_table
        generic :: design_sweep => sweep_single, sweep_table
        generic :: sensitivity => sensitivity_single, sensitivity_table
        procedure :: get_count
        procedure :: location => define_location
        procedure :: line => define_line
        procedure :: polyline => define_polyline
        procedure :: sketch => define_sketch
        procedure :: sketch_edge => define_sketch_edge
        procedure :: get_sketch
        procedure :: arc => define_arc
        procedure :: cylinder => define_cylinder
        procedure :: tube => define_tube
        procedure :: revolve => define_revolve
        procedure :: sweep => define_sweep
        procedure :: loft => define_loft
        procedure :: fill => define_fill
        procedure :: fillet => define_fillet
        procedure :: chamfer => define_chamfer
        procedure :: move => define_move
        procedure :: rotate => define_rotate
        procedure :: scale => define_scale
        procedure :: mirror => define_mirror
        procedure :: affine => define_affine
        procedure :: refine => define_refine
        procedure :: insert_knot => define_insert_knot
        procedure :: split => define_split
        procedure :: extract => define_extract
        procedure :: section => define_section
        procedure :: move_control => define_move_control
        procedure :: weight => define_weight
        procedure :: deform => define_deform
        procedure :: rectangle => define_rectangle
        procedure :: circle => define_circle
        procedure :: box => define_box
        procedure :: extrude => define_extrusion
        procedure :: end_face => define_end_face
        procedure :: assembly => define_assembly
        procedure :: member => define_member
        procedure :: mesh => define_mesh
        procedure :: get_assembly
        procedure :: get_mesh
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

    ! Preserve a more specific cause. Extended context belongs to message(),
    ! not to the bounded diagnostic sent to every client.
    subroutine fail(self,detail,code,location,suggestion)
        class(parametric_model), intent(inout) :: self
        character(*), intent(in) :: detail,location,suggestion
        integer, intent(in) :: code
        character(128) :: summary

        if (allocated(self%diagnostic_detail)) deallocate(self%diagnostic_detail)
        if (.not.self%err%has_error()) then
            summary='The design definition could not be evaluated.'
            if (len_trim(detail)<=len(summary)) summary=detail
            call self%err%set( &
                code=code, &
                category='design', &
                location=location, &
                message=summary, &
                suggestion=suggestion, &
                severity=debug_error)
        end if
        if (detail/=self%err%get_message()) self%diagnostic_detail=detail
    end subroutine

    function message(self) result(detail)
        class(parametric_model), intent(in) :: self
        character(:), allocatable :: detail
        detail=trim(self%err%get_message())
        if (.not.self%err%ok.and.allocated(self%diagnostic_detail)) detail=self%diagnostic_detail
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

    !> Read an evaluated definition without changing the model or its diagnostics.
    !! A zero operation denotes an invalid handle.
    subroutine get_definition(self,id,info,snapshot)
        class(parametric_model), intent(in) :: self
        integer, intent(in) :: id
        type(design_definition), intent(out) :: info
        class(*), allocatable, optional, intent(out) :: snapshot
        integer :: i

        if (id<1.or.id>self%count) return
        if (.not.self%names%active(id)) return
        associate(rule=>self%nodes(id)%rule)
            info%selector=rule%selector
            if(allocated(rule%placement))info%pattern=rule%placement
            info%op=rule%op
            info%source=rule%source
            info%frame_id=rule%frame_id
            info%detached=rule%detached
            if (allocated(self%nodes(id)%output)) info%rank=dimension(self%nodes(id)%output)
            if (allocated(rule%frame)) info%placement=rule%frame
            if (rule%detached) then
                info%placement=self%nodes(id)%output%frame
                if (present(snapshot)) then
                    select case(info%rank)
                    case(1)
                        allocate(snapshot,source=self%nodes(id)%output%curve)
                    case(2)
                        allocate(snapshot,source=self%nodes(id)%output%surface)
                    case(3)
                        allocate(snapshot,source=self%nodes(id)%output%volume)
                    case default
                        return
                    end select
                end if
                return
            end if
            allocate(info%inputs(size(rule%args)))
            do i=1,size(rule%args)
                if (rule%op==scalar) then
                    info%inputs(i)%text=parameter_formula(self,id)
                else if (allocated(rule%args(i)%text)) then
                    info%inputs(i)%text=rule%args(i)%text
                else
                    info%inputs(i)%number=rule%args(i)%code(1)%number%value
                end if
            end do
        end associate
    end subroutine

    !> Introduce an independent NURBS input for downstream construction.
    !! Coordinates are already in world space. The frame defines local directions.
    subroutine add_snapshot(self,name,patch,frame)
        class(parametric_model), intent(inout) :: self
        character(*), intent(in) :: name
        class(*), intent(in) :: patch
        type(coordinate_frame), optional, intent(in) :: frame
        type(geometry), allocatable :: body
        type(edit) :: change(1)
        integer :: id
        character(:),allocatable :: error

        if (.not.self%err%ok) return
        if (len_trim(name)==0.or.index(name,' ')==1.or.self%id(name)/=0) then
            call fail(self,'Choose a distinct name for the fixed input.',1621,'add_snapshot', &
                'Use an unused name without leading spaces.')
            return
        end if
        allocate(body)
        if (present(frame)) body%frame=frame
        select type(patch)
        type is(nurbs_curve)
            if (patch%err%has_error()) then
                self%err=patch%err
                if (allocated(self%diagnostic_detail)) deallocate(self%diagnostic_detail)
                return
            end if
            if (patch%is_valid()) body%curve=patch
        type is(nurbs_surface)
            if (patch%err%has_error()) then
                self%err=patch%err
                if (allocated(self%diagnostic_detail)) deallocate(self%diagnostic_detail)
                return
            end if
            if (patch%is_valid()) body%surface=patch
        type is(nurbs_volume)
            if (patch%err%has_error()) then
                self%err=patch%err
                if (allocated(self%diagnostic_detail)) deallocate(self%diagnostic_detail)
                return
            end if
            if (patch%is_valid()) body%volume=patch
        end select
        if (.not.body%frame%valid()) then
            call invalid_frame(self%err,'add_snapshot')
            if (allocated(self%diagnostic_detail)) deallocate(self%diagnostic_detail)
            return
        end if
        if (dimension(body)==0) then
            call fail(self,'A fixed input needs a valid native patch and frame.',1622,'add_snapshot', &
                'Build a valid NURBS curve, surface or volume.')
            return
        end if
        call reserve(self,self%count+1)
        call self%names%insert(name,id)
        self%count=id
        call move_alloc(body,self%nodes(id)%output)
        change(1)%id=id
        allocate(change(1)%rule)
        associate(rule=>change(1)%rule)
            rule%op=instance
            rule%detached=.true.
            allocate(rule%parents(0),rule%args(0))
        end associate
        error=''
        call finish_edit(self,change,id-1,error)
    end subroutine

    !> Return direct inputs and consumers without walking the rest of the model.
    subroutine dependencies(self,name,inputs,users)
        class(parametric_model), intent(inout) :: self
        character(*), intent(in) :: name
        integer, optional, allocatable, intent(out) :: inputs(:),users(:)
        integer :: id
        id=self%id(name)
        if (id==0) then
            call fail(self,'Unknown definition '//trim(name),1623,'parametric_model', &
                'Choose an existing definition.')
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
            call fail(self,'Unknown definition '//trim(name),1623,'parametric_model', &
                'Choose an existing definition.')
            return
        end if
        if (other/=0.and.other/=id) then
            call fail(self,'Name already in use '//trim(new_name),1624,'parametric_model', &
                'Choose a unique name or reference the existing definition.')
            return
        end if
        if (len_trim(new_name)==0.or.index(new_name,' ')==1.or. &
            (self%nodes(id)%rule%op==scalar.and..not.valid_parameter_name(new_name))) then
            call fail(self,'Invalid name '//trim(new_name),1625,'rename', &
                'Use a valid parameter name without leading spaces.')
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

    !> Retire an unused scalar without renumbering later feature handles.
    !! An empty label marks the reserved slot until Undo or serialization.
    subroutine remove_parameter(self,name)
        class(parametric_model), intent(inout) :: self
        character(*), intent(in) :: name
        integer :: id
        if (.not.self%err%ok) return
        id=self%id(name)
        if (id>0) then
            if (self%nodes(id)%rule%op==scalar) then
                if (self%nodes(id)%users%count>0) then
                    call fail(self,'Parameter '//trim(name)//' is still in use.',1626,'remove_parameter', &
                        'Remove the dependent expressions first.')
                    return
                end if
                ! Disconnect any inputs through the usual graph transaction.
                call self%set_parameter(name,'0')
                if (self%err%ok) then
                    call self%names%rename(id,'')
                    self%generation=self%generation+1
                end if
                return
            end if
        end if
        call fail(self,'Unknown parameter '//trim(name),1608,'parametric_model', &
            'Define the parameter first or correct the reference.')
    end subroutine

    !> Restore a retired parameter to its original handle and rebind its inputs.
    subroutine restore_parameter(self,id,name,formula)
        class(parametric_model), intent(inout) :: self
        integer, intent(in) :: id
        character(*), intent(in) :: name,formula
        if (.not.self%err%ok) return
        if (id<1.or.id>self%count.or..not.valid_parameter_name(name).or.self%id(name)/=0) then
            call fail(self,'Invalid parameter handle or name.',1627,'restore_parameter', &
                'Restore the original parameter identity and name.')
            return
        end if
        if (self%names%active(id)) then
            call fail(self,'Parameter handle is still active.',1628,'restore_parameter', &
                'Choose a removed parameter.')
            return
        end if
        call self%names%rename(id,name)
        call self%set_parameter(name,formula)
        if (.not.self%err%ok) call self%names%rename(id,'')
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
            call fail(self,'Unknown reference '//trim(name),1629,'detach', &
                'Select a linked feature.')
            return
        end if
        associate(rule=>self%nodes(id)%rule)
            if (rule%detached) return
            select case(rule%op)
            case(end_face,boundary,point,instance,work_frame,member_patch,sketch_edge)
                if (rule%source==0) return
            case default
                call fail(self,'Detach a face, boundary, point, instance, member, sketch edge or linked frame.',1630,'detach', &
                    'Select a feature with an active reference.')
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

    !> Cut the incoming links to native features while retaining their exact
    !! output for consumers. Only the original rules are retained for Undo.
    !! Restoring a group evaluates it atomically against the current inputs.
    subroutine freeze_features(self,ids,frozen)
        class(parametric_model), intent(inout) :: self
        integer, intent(in) :: ids(:)
        logical, intent(in) :: frozen
        type(edit),allocatable :: changes(:)
        character(:),allocatable :: error
        integer :: i,j,id

        if (.not.self%err%ok.or.size(ids)==0) return
        do i=1,size(ids)
            id=ids(i)
            if (id<1.or.id>self%count) exit
            if (self%nodes(id)%editing) exit
            if (frozen) then
                if (self%nodes(id)%rule%detached.or..not.allocated(self%nodes(id)%output)) exit
                associate(shape=>self%nodes(id)%output)
                    if (.not.(allocated(shape%curve).or.allocated(shape%surface).or.allocated(shape%volume))) exit
                end associate
            else
                if (.not.allocated(self%nodes(id)%suspended)) exit
                if (any(self%nodes(id)%suspended%parents>self%count)) exit
            end if
            self%nodes(id)%editing=.true.
        end do
        if (i>1) self%nodes(ids(:i-1))%editing=.false.
        if (i<=size(ids)) then
            call fail(self,'Choose distinct, active features to detach or restore.',1631,'freeze_features', &
                'Check the feature IDs and their frozen state.')
            return
        end if
        allocate(changes(size(ids)))
        do i=1,size(ids)
            id=ids(i)
            changes(i)%id=id
            if (frozen) then
                allocate(changes(i)%rule)
                associate(rule=>changes(i)%rule)
                    rule%op=self%nodes(id)%rule%op
                    rule%detached=.true.
                    allocate(rule%parents(0),rule%args(0))
                end associate
                call exchange_rule(self,changes(i))
                call move_alloc(changes(i)%rule,self%nodes(id)%suspended)
            else
                changes(i)%rule=self%nodes(id)%suspended
                ! Drivers may have been renamed while this feature had no incoming links.
                do j=1,size(changes(i)%rule%args)
                    call remap_expression(changes(i)%rule%args(j),self%names,0)
                end do
            end if
        end do
        if (frozen) then
            self%generation=self%generation+1
            self%evaluated=0
            self%rebuilt=0
        else
            error=''
            call finish_edit(self,changes,self%count,error)
            if (.not.self%err%ok) return
            do i=1,size(ids)
                deallocate(self%nodes(ids(i))%suspended)
            end do
        end if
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
            call fail(self,'Choose mm, cm, m, in, ft or unitless.',1632,'set_length_unit', &
                'Use a supported model unit.')
        else if (self%count/=0.and.self%unit_scale/=scale) then
            call fail(self,'Choose the model unit before adding definitions.',1633,'set_length_unit', &
                'Start a new model to change the length unit.')
        else
            self%unit_scale=scale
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
            call move_alloc(self%nodes(i)%suspended,grown(i)%suspended)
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

    !> Upper bound on handles, including retired slots with empty names.
    integer function definition_count(self)
        class(parametric_model), intent(in) :: self
        definition_count=self%count
    end function

    !> Remove an entire suffix of newly constructed definitions. Fail before
    !! removing anything if a retained definition now uses the suffix.
    subroutine discard_appended(self,keep)
        class(parametric_model), intent(inout) :: self
        integer, intent(in) :: keep
        type(edit) :: change
        integer :: i

        if (.not.self%err%ok.or.keep==self%count) return
        if (keep<0.or.keep>self%count) then
            call fail(self,'Invalid design boundary.',1634,'discard_appended', &
                'Keep a count from zero to the current definition count.')
            return
        end if
        do i=keep+1,self%count
            associate(users=>self%nodes(i)%users)
                if (users%count==0) cycle
                if (any(users%ids(:users%count)<=keep)) then
                    call fail(self,'A retained definition uses '//self%name(i),1635,'discard_appended', &
                        'Remove the dependent feature first.')
                    return
                end if
            end associate
        end do
        do i=self%count,keep+1,-1
            change%id=i
            call exchange_rule(self,change)
            deallocate(change%rule)
        end do
        do i=keep+1,self%count
            self%nodes(i)=node(users=id_list())
            self%numbers(i)=quantity()
        end do
        call self%names%truncate(keep)
        self%count=keep
        self%generation=self%generation+1
        self%evaluated=0
        self%rebuilt=0
    end subroutine

    !> Evaluate new, mutually dependent fields against the current model.
    !! Reuse the normal expression binder without copying the graph or
    !! committing names, revisions or edit counters on each keystroke.
    subroutine evaluate_inputs(self,names,formulas,values,powers)
        class(parametric_model), intent(inout) :: self
        character(*), intent(in) :: names(:),formulas(:)
        real(rk), intent(out) :: values(size(names))
        integer, intent(out) :: powers(2,size(names))
        integer :: n,i,visited,rebuilt
        integer(int64) :: rev

        if (.not.self%err%ok) return
        do i=1,size(names)
            if (self%id(names(i))==0) cycle
            call fail(self,'Name already in use. Enter '//trim(names(i))//' to reference it.',1624,'parametric_model', &
                'Choose a unique name or reference the existing definition.')
            return
        end do
        n=self%count
        rev=self%generation
        visited=self%evaluated
        rebuilt=self%rebuilt
        call self%set_parameters(names,formulas)
        if (self%err%ok) then
            do i=1,size(names)
                values(i)=self%numbers(n+i)%value
                powers(:,i)=self%numbers(n+i)%powers
            end do
            call self%discard_appended(n)
        end if
        self%generation=rev
        self%evaluated=visited
        self%rebuilt=rebuilt
    end subroutine

    subroutine set_parameter(self,name,formula,changed)
        class(parametric_model), intent(inout) :: self
        character(*), intent(in) :: name,formula
        integer, allocatable, optional, intent(out) :: changed(:)
        call self%set_parameters([name],[formula],changed)
    end subroutine

    !> Commit a batch atomically. References can point to any member of
    !! the batch, regardless of the order in which the caller supplies it.
    subroutine set_parameters(self,names,formulas,changed)
        class(parametric_model), intent(inout) :: self
        character(*), intent(in) :: names(:),formulas(:)
        integer, allocatable, optional, intent(out) :: changed(:)
        type(edit), allocatable :: edits(:)
        type(argument) :: input(1)
        integer :: i,id,old_count
        character(:), allocatable :: error

        if (.not.self%err%ok) return
        self%evaluated=0
        self%rebuilt=0
        if (size(names)/=size(formulas).or.size(names)==0) then
            call fail(self,'Supply a name and a definition for each parameter.',1636,'set_parameters', &
                'Provide equal nonempty name and expression arrays.')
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
                input(1)%text=formulas(i)
                call compile_inputs(self,edits(i)%rule,input,error)
                if (len(error)/=0) then
                    error=trim(names(i))//' - '//error
                    exit
                end if
            end do
        end if
        do i=1,size(edits)
            if (edits(i)%id/=0) self%nodes(edits(i)%id)%editing=.false.
        end do
        call finish_edit(self,edits,old_count,error,changed)
    end subroutine

    subroutine compile_inputs(self,rule,formulas,error)
        class(parametric_model), intent(inout) :: self
        type(definition), intent(inout) :: rule
        type(argument), intent(in) :: formulas(:)
        character(:), allocatable, intent(out) :: error
        integer, allocatable :: refs(:)
        type(id_list) :: parents
        integer :: i,j,id

        error=''
        allocate(rule%args(size(formulas)))
        if (rule%source/=0) call parents%append(rule%source)
        if (rule%frame_id>0) call parents%append(rule%frame_id)
        if (allocated(rule%others)) then
            do i=1,size(rule%others)
                call parents%append(rule%others(i))
            end do
        end if
        do i=1,size(formulas)
            if (.not.allocated(formulas(i)%text)) then
                if (.not.ieee_is_finite(formulas(i)%number)) then
                    error='Supply a finite number.'
                    return
                end if
                call replace_literal(rule%args(i),quantity(formulas(i)%number,[0,0]))
                cycle
            end if
            call compile_expression(formulas(i)%text,self%names,self%unit_scale,rule%args(i),refs,error,self%err)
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
            call fail(self,'Supply a known parameter and a finite value.',1637,'set_value', &
                'Use an existing literal and a finite number.')
            return
        end if
        if (self%nodes(id)%rule%op/=scalar) then
            call fail(self,'Expected a numerical parameter '//trim(name),1638,'set_value', &
                'Choose a scalar parameter.')
            return
        end if
        if (.not.self%nodes(id)%rule%args(1)%editable) then
            call fail(self,'Edit the expression or its driving parameters for '//trim(name),1639,'set_value', &
                'Change a driving literal or use set_parameter.')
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
            call fail(self,'Expected a positive integer count for '//trim(name),1640,'get_count', &
                'Use a positive whole number without units.')
            return
        end if
        count=int(value)
    end subroutine

    function parameter_formula(self,id) result(formula)
        class(parametric_model), intent(in) :: self
        integer, intent(in) :: id
        character(:),allocatable :: formula
        character(80) :: text
        if (allocated(self%nodes(id)%rule%args(1)%text)) then
            formula=self%nodes(id)%rule%args(1)%text
        else
            write(text,'(g0)') self%numbers(id)%value
            formula=trim(text)
            if (self%numbers(id)%powers(1)==1) formula=formula//' '//trim(self%unit)
            if (self%numbers(id)%powers(2)==1) formula=formula//' rad'
        end if
    end function

    !> Read an evaluated scalar by local definition handle without changing model state.
    !! A retired handle, feature or unknown handle returns found = .false.
    pure subroutine read_parameter(self,id,value,found,powers)
        class(parametric_model), intent(in) :: self
        integer, intent(in) :: id
        real(rk), intent(out) :: value
        logical, intent(out) :: found
        integer, optional, intent(out) :: powers(2)

        value=0
        found=.false.
        if (present(powers)) powers=0
        if (id<1.or.id>self%count) return
        if (.not.self%names%active(id)) return
        if (self%nodes(id)%rule%op/=scalar) return
        value=self%numbers(id)%value
        if (present(powers)) powers=self%numbers(id)%powers
        found=.true.
    end subroutine

    !> Retrieve a value in model units and optionally its expression and
    !! dimensional exponents (length, angle). Angles use radians.
    subroutine get_parameter(self,name,value,formula,powers,editable)
        class(parametric_model), intent(inout) :: self
        character(*), intent(in) :: name
        real(rk), intent(out) :: value
        character(:), allocatable, optional, intent(out) :: formula
        integer, optional, intent(out) :: powers(2)
        logical, optional, intent(out) :: editable
        integer :: id
        logical :: found

        id=self%names%find(name)
        call self%read_parameter(id,value,found,powers)
        if (found) then
            if (present(editable)) editable=self%nodes(id)%rule%args(1)%editable
            if (present(formula)) formula=parameter_formula(self,id)
            return
        end if
        if (present(editable)) editable=.false.
        if (present(formula)) formula=''
        call fail(self,'Unknown parameter '//trim(name),1608,'parametric_model', &
            'Define the parameter first or correct the reference.')
    end subroutine


    !> Register a reusable working frame, or follow the local frame at
    !! another output (for example a point anchored to a planar face).
    subroutine set_frame(self,name,frame,source,changed)
        class(parametric_model), intent(inout) :: self
        character(*), intent(in) :: name
        type(coordinate_frame), optional, intent(in) :: frame
        character(*), optional, intent(in) :: source
        integer, allocatable, optional, intent(out) :: changed(:)
        call define_feature(self,name,work_frame,[argument ::],frame,source,changed=changed)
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
        call fail(self,'Expected one working frame for '//trim(name),1641,'get_frame', &
            'Select an existing coordinate frame.')
    end subroutine

    !> Select a parametric side by meaning, independent of display order.
    !! A volume supplies a face, a surface an edge and a curve an endpoint.
    subroutine define_boundary(self,name,source,side)
        class(parametric_model), intent(inout) :: self
        character(*), intent(in) :: name,source,side
        integer :: index
        index=connection_side(side,3)
        if (index==0) index=connection_side(side,1)
        call define_feature(self,name,boundary,[argument ::],source=source,selector=index)
    end subroutine

    !> Anchor to normalized coordinates in the actual active knot domains.
    subroutine define_point(self,name,source,parameters)
        class(parametric_model), intent(inout) :: self
        character(*), intent(in) :: name,source
        real(rk), intent(in) :: parameters(:)
        call define_feature(self,name,point,[argument ::],source=source,parameters=parameters)
    end subroutine

    subroutine get_point(self,name,xyz)
        class(parametric_model), intent(inout) :: self
        character(*), intent(in) :: name
        real(rk), intent(out) :: xyz(3)
        integer :: id
        id=self%id(name)
        if (id>0) then
            if (any(self%nodes(id)%rule%op==[point,boundary,location])) then
                if (dimension(self%nodes(id)%output)==0) then
                    xyz=self%nodes(id)%output%frame%origin
                    return
                end if
            end if
        end if
        xyz=0
        call fail(self,'Expected a point named '//trim(name),1642,'get_point', &
            'Select a point feature.')
    end subroutine


    ! Scalars bind either as native numbers or as compiled expressions. A
    ! numeric argument never passes through a decimal conversion during edits.
    elemental subroutine bind_input(arg,value)
        type(argument), intent(out) :: arg
        class(*), intent(in) :: value
        select type(value)
        type is(character(*))
            arg%text=trim(value)
        type is(real(rk))
            arg%number=value
        type is(integer)
            arg%number=real(value,rk)
        class default
            arg%text=''
        end select
    end subroutine

    subroutine bind_vector(self,args,xyz)
        class(parametric_model), intent(inout) :: self
        type(argument), intent(inout) :: args(3)
        class(*), optional, intent(in) :: xyz(:)
        if (.not.present(xyz).or..not.self%err%ok) return
        if (size(xyz)/=3) then
            call fail(self,'Supply three coordinates for X, Y and Z.',1643,'location', &
                'Use a vector with X, Y and Z components.')
            return
        end if
        call bind_input(args,xyz)
    end subroutine

    !> Register a fixed placement for additional copies. Optional drivers
    !! override the corresponding fields. A driven angle is in radians.
    subroutine define_pattern(self,name,source,placement,copies,direction,angle,origin,frame_name)
        class(parametric_model), intent(inout) :: self
        character(*), intent(in) :: name,source
        type(geometry_pattern), intent(in) :: placement
        class(*), optional, intent(in) :: copies,direction(:),angle,origin(:)
        character(*), optional, intent(in) :: frame_name
        type(argument) :: a(8)

        if (present(copies).or.present(direction).or.present(angle).or.present(origin)) then
            a(1)%number=real(placement%copies,rk)
            a(2:4)%number=placement%direction
            a(5)%number=placement%angle*(acos(-1.0_rk)/180.0_rk)
            a(6:8)%number=placement%origin
            if (present(copies)) call bind_input(a(1),copies)
            call bind_vector(self,a(2:4),direction)
            if (present(angle)) call bind_input(a(5),angle)
            call bind_vector(self,a(6:8),origin)
            call define_feature(self,name,pattern,a,source=source,placement=placement,frame_name=frame_name)
        else
            call define_feature(self,name,pattern,[argument ::],source=source,placement=placement,frame_name=frame_name)
        end if
    end subroutine

    !> A free point in local coordinates, distinct from a point on a patch.
    subroutine define_location(self,name,xyz,frame,frame_name)
        class(parametric_model), intent(inout) :: self
        character(*), intent(in) :: name
        class(*), intent(in) :: xyz(:)
        type(coordinate_frame), optional, intent(in) :: frame
        character(*), optional, intent(in) :: frame_name
        type(argument) :: a(3)
        call bind_vector(self,a,xyz)
        call define_feature(self,name,location,a,frame,frame_name)
    end subroutine

    subroutine define_line(self,name,first,last,frame,frame_name)
        class(parametric_model), intent(inout) :: self
        character(*), intent(in) :: name
        class(*), intent(in) :: first(:),last(:)
        type(coordinate_frame), optional, intent(in) :: frame
        character(*), optional, intent(in) :: frame_name
        type(argument) :: a(6)
        call bind_vector(self,a(:3),first)
        call bind_vector(self,a(4:),last)
        call define_feature(self,name,polyline,a,frame,frame_name)
    end subroutine

    !> Each row of points is one XYZ vertex, in the chosen frame.
    subroutine define_polyline(self,name,points,frame,frame_name)
        class(parametric_model), intent(inout) :: self
        character(*), intent(in) :: name
        class(*), intent(in) :: points(:,:)
        type(coordinate_frame), optional, intent(in) :: frame
        character(*), optional, intent(in) :: frame_name
        type(argument), allocatable :: a(:)
        integer :: i
        if (.not.self%err%ok) return
        if (size(points,2)/=3.or.size(points,1)<2) then
            call fail(self,'Supply at least two XYZ vertices, one per row.',1644,'polyline', &
                'Use a matrix with three columns and at least two rows.')
            return
        end if
        allocate(a(size(points)))
        do i=1,size(points,1)
            call bind_input(a(3*i-2:3*i),points(i,:))
        end do
        call define_feature(self,name,polyline,a,frame,frame_name)
    end subroutine

    !> Constrain a polyline in a fixed or named working frame.
    !! Each row is a local XY or XYZ point. Constraints refer to one-based point
    !! numbers and to entries in dimensions. Do not repeat the first point
    !! for a closed profile. A fix constraint locks a point to its inputs.
    subroutine define_sketch(self,name,points,constraints,dimensions,closed,frame,frame_name)
        class(parametric_model), intent(inout) :: self
        character(*), intent(in) :: name
        class(*), intent(in) :: points(:,:)
        type(sketch_constraint), intent(in) :: constraints(:)
        class(*), optional, intent(in) :: dimensions(:)
        logical, optional, intent(in) :: closed
        type(coordinate_frame), optional, intent(in) :: frame
        character(*), optional, intent(in) :: frame_name
        type(argument), allocatable :: a(:)
        type(sketch_layout) :: layout
        character(:), allocatable :: error
        integer :: i,n,m,ndim

        if (.not.self%err%ok) return
        n=size(points,1)
        ndim=size(points,2)
        layout%ndim=ndim
        m=0
        if (present(dimensions)) m=size(dimensions)
        layout%rules=constraints
        if (present(closed)) layout%closed=closed
        call check_sketch(layout,n,m,error)
        if (len(error)/=0) then
            call fail(self,trim(name)//' - '//error,1682,'sketch', &
                'Check the vertex indices, constraints and driving dimensions.')
            return
        end if
        allocate(a(ndim*n+m))
        do i=1,n
            call bind_input(a(ndim*(i-1)+1:ndim*i),points(i,:))
        end do
        if (present(dimensions)) call bind_input(a(ndim*n+1:),dimensions)
        call define_feature(self,name,sketch,a,frame,frame_name,selector=n,layout=layout)
    end subroutine

    !> Name a segment in sketch order. On a closed profile the final
    !! segment goes from the last vertex to the first.
    subroutine define_sketch_edge(self,name,source,index)
        class(parametric_model), intent(inout) :: self
        character(*), intent(in) :: name,source
        integer, intent(in) :: index
        call define_feature(self,name,sketch_edge,[argument ::],source=source,selector=index)
    end subroutine

    !> Return local XY or XYZ vertices without the closing duplicate, the number
    !! of remaining degrees of freedom and indices of redundant constraints.
    subroutine get_sketch(self,name,points,free_dof,redundant)
        class(parametric_model), intent(inout) :: self
        character(*), intent(in) :: name
        real(rk), allocatable, optional, intent(out) :: points(:,:)
        integer, optional, intent(out) :: free_dof
        integer, allocatable, optional, intent(out) :: redundant(:)
        integer :: id,i,n,ndim
        real(rk) :: xyz(3)

        id=self%id(name)
        if (id>0) then
            if (self%nodes(id)%rule%op==sketch) then
                associate(body=>self%nodes(id)%output)
                    if (present(free_dof)) free_dof=body%report%free
                    if (present(redundant)) redundant=body%report%redundant
                    if (present(points)) then
                        n=self%nodes(id)%rule%selector
                        ndim=self%nodes(id)%rule%layout%ndim
                        allocate(points(n,ndim))
                        do i=1,n
                            xyz=body%frame%point_to_local(body%curve%get_Xc(i))
                            points(i,:)=xyz(:ndim)
                        end do
                    end if
                end associate
                return
            end if
        end if
        call fail(self,'Expected a sketch named '//trim(name),1645,'get_sketch', &
            'Select an existing sketch.')
    end subroutine

    subroutine define_arc(self,name,radius,start,angle,frame,frame_name)
        class(parametric_model), intent(inout) :: self
        character(*), intent(in) :: name
        class(*), intent(in) :: radius,start,angle
        type(coordinate_frame), optional, intent(in) :: frame
        character(*), optional, intent(in) :: frame_name
        type(argument) :: a(3)
        call bind_input(a(1),radius)
        call bind_input(a(2),start)
        call bind_input(a(3),angle)
        call define_feature(self,name,arc,a,frame,frame_name)
    end subroutine

    subroutine define_cylinder(self,name,radius,height,frame,frame_name)
        class(parametric_model), intent(inout) :: self
        character(*), intent(in) :: name
        class(*), intent(in) :: radius,height
        type(coordinate_frame), optional, intent(in) :: frame
        character(*), optional, intent(in) :: frame_name
        type(argument) :: a(2)
        call bind_input(a(1),radius)
        call bind_input(a(2),height)
        call define_feature(self,name,cylinder,a,frame,frame_name)
    end subroutine

    subroutine define_tube(self,name,inner,outer,height,frame,frame_name)
        class(parametric_model), intent(inout) :: self
        character(*), intent(in) :: name
        class(*), intent(in) :: inner,outer,height
        type(coordinate_frame), optional, intent(in) :: frame
        character(*), optional, intent(in) :: frame_name
        type(argument) :: a(3)
        call bind_input(a(1),inner)
        call bind_input(a(2),outer)
        call bind_input(a(3),height)
        call define_feature(self,name,tube,a,frame,frame_name)
    end subroutine

    !> The axis and pivot are local to the source frame unless named explicitly.
    subroutine define_revolve(self,name,source,axis,angle,pivot,frame_name)
        class(parametric_model), intent(inout) :: self
        character(*), intent(in) :: name,source
        class(*), intent(in) :: axis(:),angle
        class(*), optional, intent(in) :: pivot(:)
        character(*), optional, intent(in) :: frame_name
        type(argument) :: a(7)
        call bind_vector(self,a(:3),axis)
        call bind_input(a(4),angle)
        call bind_vector(self,a(5:),pivot)
        call define_feature(self,name,revolution,a,source=source,frame_name=frame_name)
    end subroutine

    !> Supply a positive tolerance to use minimum-twist transport. Omit
    !! tolerance for an exact translational sweep.
    subroutine define_sweep(self,name,source,path,tolerance,frame_name)
        class(parametric_model), intent(inout) :: self
        character(*), intent(in) :: name,source,path
        class(*), optional, intent(in) :: tolerance
        character(*), optional, intent(in) :: frame_name
        type(argument) :: a(1)
        if (present(tolerance)) call bind_input(a(1),tolerance)
        call define_feature(self,name,sweeping,a(:merge(1,0,present(tolerance))),source=source,others=[path],frame_name=frame_name)
    end subroutine

    subroutine define_loft(self,name,sections,degree)
        class(parametric_model), intent(inout) :: self
        character(*), intent(in) :: name,sections(:)
        class(*), optional, intent(in) :: degree
        type(argument) :: a(1)
        if (.not.self%err%ok) return
        if (size(sections)<2) then
            call fail(self,'Choose at least two sections.',1646,'loft', &
                'Supply two or more profiles of the same kind.')
            return
        end if
        a(1)%number=min(size(sections)-1,3)
        if (present(degree)) call bind_input(a(1),degree)
        call define_feature(self,name,lofting,a,source=sections(1),others=sections(2:))
    end subroutine

    subroutine define_fill(self,name,boundaries)
        class(parametric_model), intent(inout) :: self
        character(*), intent(in) :: name,boundaries(:)
        if (.not.self%err%ok) return
        if (size(boundaries)/=4.and.size(boundaries)/=6) then
            call fill_count_error(self%err,'fill_matched')
            return
        end if
        call define_feature(self,name,filling,[argument ::],source=boundaries(1),others=boundaries(2:))
    end subroutine

    subroutine define_fillet(self,name,source,corner,radius)
        class(parametric_model), intent(inout) :: self
        character(*), intent(in) :: name,source
        integer, intent(in) :: corner
        class(*), intent(in) :: radius
        type(argument) :: a(1)
        call bind_input(a(1),radius)
        call define_feature(self,name,fillet,a,source=source,selector=corner)
    end subroutine

    subroutine define_chamfer(self,name,source,corner,distance,distance_out)
        class(parametric_model), intent(inout) :: self
        character(*), intent(in) :: name,source
        integer, intent(in) :: corner
        class(*), intent(in) :: distance
        class(*), optional, intent(in) :: distance_out
        type(argument) :: a(2)
        call bind_input(a,distance)
        if (present(distance_out)) call bind_input(a(2),distance_out)
        call define_feature(self,name,chamfer,a,source=source,selector=corner)
    end subroutine

    subroutine define_move(self,name,source,offset,frame_name)
        class(parametric_model), intent(inout) :: self
        character(*), intent(in) :: name,source
        class(*), intent(in) :: offset(:)
        character(*), optional, intent(in) :: frame_name
        type(argument) :: a(3)
        call bind_vector(self,a,offset)
        call define_feature(self,name,translation,a,source=source,frame_name=frame_name)
    end subroutine

    subroutine define_rotate(self,name,source,axis,angle,pivot,frame_name)
        class(parametric_model), intent(inout) :: self
        character(*), intent(in) :: name,source
        class(*), intent(in) :: axis(:),angle
        class(*), optional, intent(in) :: pivot(:)
        character(*), optional, intent(in) :: frame_name
        type(argument) :: a(7)
        call bind_vector(self,a(:3),axis)
        call bind_input(a(4),angle)
        call bind_vector(self,a(5:),pivot)
        call define_feature(self,name,rotation,a,source=source,frame_name=frame_name)
    end subroutine

    subroutine define_scale(self,name,source,factors,pivot,frame_name)
        class(parametric_model), intent(inout) :: self
        character(*), intent(in) :: name,source
        class(*), intent(in) :: factors(:)
        class(*), optional, intent(in) :: pivot(:)
        character(*), optional, intent(in) :: frame_name
        type(argument) :: a(6)
        call bind_vector(self,a(:3),factors)
        call bind_vector(self,a(4:),pivot)
        call define_feature(self,name,scaling,a,source=source,frame_name=frame_name)
    end subroutine

    subroutine define_mirror(self,name,source,normal,pivot,frame_name)
        class(parametric_model), intent(inout) :: self
        character(*), intent(in) :: name,source
        class(*), intent(in) :: normal(:)
        class(*), optional, intent(in) :: pivot(:)
        character(*), optional, intent(in) :: frame_name
        type(argument) :: a(6)
        call bind_vector(self,a(:3),normal)
        call bind_vector(self,a(4:),pivot)
        call define_feature(self,name,reflection,a,source=source,frame_name=frame_name)
    end subroutine

    subroutine define_affine(self,name,source,linear,offset,pivot,frame_name)
        class(parametric_model), intent(inout) :: self
        character(*), intent(in) :: name,source
        class(*), intent(in) :: linear(:,:)
        class(*), optional, intent(in) :: offset(:),pivot(:)
        character(*), optional, intent(in) :: frame_name
        type(argument) :: a(15)
        integer :: i
        if (.not.self%err%ok) return
        if (any(shape(linear)/=3)) then
            call fail(self,'Supply a 3 by 3 affine matrix.',1647,'affine', &
                'Set all nine entries of the spatial matrix.')
            return
        end if
        do i=1,3
            call bind_input(a(3*i-2:3*i),linear(:,i))
        end do
        call bind_vector(self,a(10:12),offset)
        call bind_vector(self,a(13:15),pivot)
        call define_feature(self,name,affine,a,source=source,frame_name=frame_name)
    end subroutine

    !> Split each nonempty span into parts after optional degree elevation.
    subroutine define_refine(self,name,source,axis,parts,increase)
        class(parametric_model), intent(inout) :: self
        character(*), intent(in) :: name,source
        integer, intent(in) :: axis
        class(*), intent(in) :: parts
        class(*), optional, intent(in) :: increase
        type(argument) :: a(2)
        call bind_input(a(1),parts)
        if (present(increase)) call bind_input(a(2),increase)
        call define_feature(self,name,refinement,a,source=source,selector=axis)
    end subroutine

    subroutine define_insert_knot(self,name,source,axis,at,multiplicity)
        class(parametric_model), intent(inout) :: self
        character(*), intent(in) :: name,source
        integer, intent(in) :: axis
        class(*), intent(in) :: at
        class(*), optional, intent(in) :: multiplicity
        type(argument) :: a(2)
        call bind_input(a(1),at)
        a(2)%number=1
        if (present(multiplicity)) call bind_input(a(2),multiplicity)
        call define_feature(self,name,insertion,a,source=source,selector=axis)
    end subroutine

    !> Select one half of a split using a normalized position and side.
    subroutine define_split(self,name,source,axis,at,side)
        class(parametric_model), intent(inout) :: self
        character(*), intent(in) :: name,source,side
        integer, intent(in) :: axis
        class(*), intent(in) :: at
        type(argument) :: a(1)
        integer :: part
        if (.not.self%err%ok) return
        part=connection_side(side,1)
        if (part==0.or.axis<1.or.axis>3) then
            call fail(self,'Choose a valid axis and the left or right part of a split.',1648,'split', &
                'Specify the split direction and which part to keep.')
            return
        end if
        call bind_input(a(1),at)
        call define_feature(self,name,subdivision,a,source=source,selector=merge(-axis,axis,part==1))
    end subroutine

    subroutine define_extract(self,name,source,axis,lower,upper)
        class(parametric_model), intent(inout) :: self
        character(*), intent(in) :: name,source
        integer, intent(in) :: axis
        class(*), intent(in) :: lower,upper
        type(argument) :: a(2)
        call bind_input(a(1),lower)
        call bind_input(a(2),upper)
        call define_feature(self,name,extraction,a,source=source,selector=axis)
    end subroutine

    subroutine define_section(self,name,source,axis,at)
        class(parametric_model), intent(inout) :: self
        character(*), intent(in) :: name,source
        integer, intent(in) :: axis
        class(*), intent(in) :: at
        type(argument) :: a(1)
        call bind_input(a(1),at)
        call define_feature(self,name,section,a,source=source,selector=axis)
    end subroutine

    !> Joins use one-based member numbers, with side IDs 1:6 for U-, U+,
    !! V-, V+, W-, W+. Each member is a named feature of the same rank.
    subroutine define_assembly(self,name,members,joins)
        class(parametric_model), intent(inout) :: self
        character(*), intent(in) :: name,members(:)
        type(multipatch_connection), intent(in) :: joins(:)
        if (.not.self%err%ok) return
        if (size(members)<2.or.size(joins)==0) then
            call fail(self,'Supply at least two members and their oriented joins.',1649,'assembly', &
                'Provide the member names and their boundary joins.')
            return
        end if
        call define_feature(self,name,assembly,[argument ::],source=members(1),others=members(2:),joins=joins)
    end subroutine

    !> Select the current member by its source identity, even after reordering.
    subroutine define_member(self,name,source,member)
        class(parametric_model), intent(inout) :: self
        character(*), intent(in) :: name,source,member
        call define_feature(self,name,member_patch,[argument ::],source=source,others=[member])
    end subroutine

    !> Choose directional cell counts or a physical edge length. Each
    !! interface propagates the larger count along corresponding axes.
    subroutine define_mesh(self,name,source,counts,target_size)
        class(parametric_model), intent(inout) :: self
        character(*), intent(in) :: name,source
        class(*), optional, intent(in) :: counts(:),target_size
        type(argument) :: a(3)
        integer :: n
        if (.not.self%err%ok) return
        if (present(counts).eqv.present(target_size)) then
            call fail(self,'Choose either cell counts or a target size.',1650,'mesh', &
                'Set exactly one sizing method.')
            return
        end if
        if (present(counts)) then
            n=size(counts)
            if (n<1.or.n>3) then
                call fail(self,'Supply one cell count per parameter direction.',1651,'mesh', &
                    'Match the counts to the assembly dimension.')
                return
            end if
            call bind_input(a(:n),counts)
            call define_feature(self,name,meshing,a(:n),source=source)
        else
            call bind_input(a(1),target_size)
            call define_feature(self,name,meshing,a(:1),source=source,selector=1)
        end if
    end subroutine

    !> Return a native multipatch, independent of subsequent model edits.
    subroutine get_assembly(self,name,group)
        class(parametric_model), intent(inout) :: self
        character(*), intent(in) :: name
        class(*), intent(out) :: group
        integer :: id
        id=self%id(name)
        if (id>0) then
            if (allocated(self%nodes(id)%output)) then
                if (allocated(self%nodes(id)%output%group)) then
                    associate(g=>self%nodes(id)%output%group)
                        select type(group)
                        type is(nurbs_multipatch_curve)
                            if (allocated(g%curves)) then
                                group=g%curves
                                return
                            end if
                        type is(nurbs_multipatch_surface)
                            if (allocated(g%surfaces)) then
                                group=g%surfaces
                                return
                            end if
                        type is(nurbs_multipatch_volume)
                            if (allocated(g%volumes)) then
                                group=g%volumes
                                return
                            end if
                        end select
                    end associate
                end if
            end if
        end if
        call fail(self,'Expected a multipatch of the requested dimension named '//trim(name),1652,'get_assembly', &
            'Choose an assembly of the requested rank.')
    end subroutine

    !> Request only the arrays needed. Counts have shape (direction,member).
    subroutine get_mesh(self,name,points,cells,counts)
        class(parametric_model), intent(inout) :: self
        character(*), intent(in) :: name
        real(rk), optional, allocatable, intent(out) :: points(:,:)
        integer, optional, allocatable, intent(out) :: cells(:,:),counts(:,:)
        integer :: id
        id=self%id(name)
        if (id>0) then
            if (self%nodes(id)%rule%op==meshing) then
                associate(mesh=>self%nodes(id)%output%mesh)
                    if (present(points)) points=mesh%points
                    if (present(cells)) cells=mesh%cells
                    if (present(counts)) counts=mesh%counts
                end associate
                return
            end if
        end if
        call fail(self,'Expected a conforming mesh named '//trim(name),1653,'get_mesh', &
            'Choose a generated mesh.')
    end subroutine

    subroutine define_move_control(self,name,source,index,offset,frame_name,member)
        class(parametric_model), intent(inout) :: self
        character(*), intent(in) :: name,source
        integer, intent(in) :: index
        class(*), intent(in) :: offset(:)
        character(*), optional, intent(in) :: frame_name,member
        type(argument) :: a(3)
        call bind_vector(self,a,offset)
        if (present(member)) then
            call define_feature(self,name,control,a,source=source,selector=index,frame_name=frame_name,others=[member])
        else
            call define_feature(self,name,control,a,source=source,selector=index,frame_name=frame_name)
        end if
    end subroutine

    subroutine define_weight(self,name,source,index,value,member)
        class(parametric_model), intent(inout) :: self
        character(*), intent(in) :: name,source
        integer, intent(in) :: index
        class(*), intent(in) :: value
        character(*), optional, intent(in) :: member
        type(argument) :: a(1)
        call bind_input(a(1),value)
        if (present(member)) then
            call define_feature(self,name,weight,a,source=source,selector=index,others=[member])
        else
            call define_feature(self,name,weight,a,source=source,selector=index)
        end if
    end subroutine

    !> Fit the Core control lattice to the current source, then displace a
    !! handle or row in local coordinates. Row zero means one handle.
    subroutine define_deform(self,name,source,handle,offset,nc,row,handle_weight,frame_name)
        class(parametric_model), intent(inout) :: self
        character(*), intent(in) :: name,source
        integer, intent(in) :: handle
        class(*), intent(in) :: offset(:)
        integer, optional, intent(in) :: nc(3),row
        class(*), optional, intent(in) :: handle_weight
        character(*), optional, intent(in) :: frame_name
        type(argument) :: a(8)
        a(:3)%number=3
        if (present(nc)) a(:3)%number=real(nc,rk)
        if (present(row)) a(4)%number=row
        call bind_vector(self,a(5:7),offset)
        if (present(handle_weight)) call bind_input(a(8),handle_weight)
        call define_feature(self,name,deformation,a(:merge(8,7,present(handle_weight))),source=source, &
            selector=handle,frame_name=frame_name)
    end subroutine

    subroutine define_instance(self,name,source,index)
        class(parametric_model), intent(inout) :: self
        character(*), intent(in) :: name,source
        integer, intent(in) :: index
        call define_feature(self,name,instance,[argument ::],source=source,selector=index)
    end subroutine

    !> Supply a fixed or a named frame. With both, the fixed placement is local.
    !! Lengths can be literals, named parameters or complete expressions.
    subroutine define_rectangle(self,name,width,height,frame,frame_name)
        class(parametric_model), intent(inout) :: self
        character(*), intent(in) :: name
        class(*), intent(in) :: width,height
        type(coordinate_frame), optional, intent(in) :: frame
        character(*), optional, intent(in) :: frame_name
        type(argument) :: formulas(2)
        call bind_input(formulas(1),width)
        call bind_input(formulas(2),height)
        call define_feature(self,name,rectangle,formulas,frame,frame_name)
    end subroutine

    subroutine define_circle(self,name,radius,frame,frame_name)
        class(parametric_model), intent(inout) :: self
        character(*), intent(in) :: name
        class(*), intent(in) :: radius
        type(coordinate_frame), optional, intent(in) :: frame
        character(*), optional, intent(in) :: frame_name
        type(argument) :: formulas(1)
        call bind_input(formulas(1),radius)
        call define_feature(self,name,circle,formulas,frame,frame_name)
    end subroutine

    subroutine define_box(self,name,width,depth,height,frame,frame_name)
        class(parametric_model), intent(inout) :: self
        character(*), intent(in) :: name
        class(*), intent(in) :: width,depth,height
        type(coordinate_frame), optional, intent(in) :: frame
        character(*), optional, intent(in) :: frame_name
        type(argument) :: formulas(3)
        call bind_input(formulas(1),width)
        call bind_input(formulas(2),depth)
        call bind_input(formulas(3),height)
        call define_feature(self,name,box,formulas,frame,frame_name)
    end subroutine

    !> Signed distance along a direction in source coordinates, default local Z.
    subroutine define_extrusion(self,name,source,distance,direction)
        class(parametric_model), intent(inout) :: self
        character(*), intent(in) :: name,source
        class(*), intent(in) :: distance
        class(*), optional, intent(in) :: direction(:)
        type(argument) :: formulas(4)
        call bind_input(formulas(1),distance)
        if (present(direction)) call bind_vector(self,formulas(2:),direction)
        call define_feature(self,name,extrusion,formulas(:merge(4,1,present(direction))),source=source)
    end subroutine

    !> Retain a reference to the final W face of a solid extrusion.
    subroutine define_end_face(self,name,source)
        class(parametric_model), intent(inout) :: self
        character(*), intent(in) :: name,source
        call define_feature(self,name,end_face,[argument ::],source=source)
    end subroutine

    subroutine define_feature(self,name,op,formulas,frame,source,selector,parameters,placement,others,frame_name,joins,layout,changed)
        class(parametric_model), intent(inout) :: self
        character(*), intent(in) :: name
        type(argument), intent(in) :: formulas(:)
        integer, intent(in) :: op
        type(coordinate_frame), optional, intent(in) :: frame
        character(*), optional, intent(in) :: source
        integer, optional, intent(in) :: selector
        real(rk), optional, intent(in) :: parameters(:)
        type(geometry_pattern), optional, intent(in) :: placement
        character(*), optional, intent(in) :: others(:),frame_name
        type(multipatch_connection), optional, intent(in) :: joins(:)
        type(sketch_layout), optional, intent(in) :: layout
        integer, allocatable, optional, intent(out) :: changed(:)
        type(edit) :: change(1)
        character(:), allocatable :: error
        integer :: old_count,id,parent,i,n

        if (.not.self%err%ok) return
        self%evaluated=0
        self%rebuilt=0
        if (present(changed)) allocate(changed(0))
        if (len_trim(name)==0.or.index(name,' ')==1) then
            call fail(self,'Choose a feature name without leading spaces.',1654,'parametric_model', &
                'Use a nonempty name without leading spaces.')
            return
        end if
        id=self%names%find(name)
        if (id/=0) then
            if (allocated(self%nodes(id)%suspended)) then
                call fail(self,'Restore the feature before redefining it.',1655,'parametric_model', &
                    'Restore or rename the detached feature.')
                return
            end if
            if (self%nodes(id)%rule%op/=op) then
                call fail(self,'Name belongs to another operation '//trim(name),1656,'parametric_model', &
                    'Choose a new feature name.')
                return
            end if
        end if
        allocate(change(1)%rule)
        associate(rule=>change(1)%rule)
            rule%op=op
            if (present(selector)) rule%selector=selector
            if (present(parameters)) then
                if (size(parameters)<1.or.size(parameters)>3) then
                    call fail(self,'Specify one parameter per direction.',1657,'point', &
                        'Match the number of parameters to the source rank.')
                    return
                end if
                rule%selector=size(parameters)
                rule%parameters(:size(parameters))=parameters
            end if
            if (present(placement)) rule%placement=placement
            if (present(joins)) rule%joins=joins
            if (present(layout)) rule%layout=layout
            if (present(frame).and.present(source).and..not.relative_placement(op)) then
                call fail(self,'Choose either a fixed or a linked frame.',1658,'set_frame', &
                    'Supply one placement frame.')
                return
            end if
            if (present(frame)) then
                if (.not.frame%valid()) then
                    call invalid_frame(self%err,'set_frame')
                    if (allocated(self%diagnostic_detail)) deallocate(self%diagnostic_detail)
                    return
                end if
                rule%frame=frame
            else if (.not.present(source)) then
                allocate(rule%frame)
            end if
            if (present(source)) then
                parent=self%names%find(source)
                if (parent==0) then
                    call fail(self,'Unknown feature '//trim(source),1659,'parametric_model', &
                        'Create the referenced feature first.')
                    return
                end if
                if (self%nodes(parent)%rule%op==scalar) then
                    call fail(self,'Expected source geometry for '//trim(name),1660,'parametric_model', &
                        'Reference a geometry feature instead of a parameter.')
                    return
                end if
                if (present(frame)) then
                    if (self%nodes(parent)%rule%op/=work_frame) then
                        call fail(self,'A relative placement requires a named frame.',1661,'set_frame', &
                            'Choose a named frame as the reference.')
                        return
                    end if
                    rule%frame_id=parent
                else
                    rule%source=parent
                end if
            end if
            if (present(frame_name)) then
                rule%frame_id=self%id(frame_name)
                if (rule%frame_id>0) then
                    if (self%nodes(rule%frame_id)%rule%op/=work_frame) rule%frame_id=0
                end if
                if (rule%frame_id==0) then
                    call fail(self,'Unknown working frame '//trim(frame_name),1662,'set_frame', &
                        'Define or select an existing frame.')
                    return
                end if
            end if
            n=0
            if (present(others)) then
                n=size(others)
                allocate(rule%others(n))
                do i=1,n
                    parent=self%id(others(i))
                    if (parent>0) then
                        if (self%nodes(parent)%rule%op==scalar) parent=0
                    end if
                    if (parent==0) then
                        call fail(self,'Expected source geometry for '//trim(others(i)),1660,'parametric_model', &
                            'Reference a geometry feature instead of a parameter.')
                        return
                    end if
                    rule%others(i)=parent
                end do
            end if
            if (.not.valid_layout(op,size(formulas),n,rule%selector)) then
                call fail(self,trim(name)//' - Check the input count, axis and selection index.',1663,'parametric_model', &
                    'Match the arguments to the requested feature.')
                return
            end if
            call compile_inputs(self,rule,formulas,error)
            if (len(error)/=0) then
                call fail(self,trim(name)//' - '//error,1683,'parametric_model', &
                    'Check the feature expression and referenced parameters.')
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
        call finish_edit(self,change,old_count,error,changed)
    end subroutine

    pure logical function relative_placement(op) result(ok)
        integer,intent(in) :: op
        ok=any(op==[rectangle,circle,box,location,polyline,arc,cylinder,tube])
    end function

    logical function same_inputs(a,b)
        type(definition), intent(in) :: a,b
        integer :: i
        same_inputs=.false.
        if (a%source/=b%source.or.size(a%args)/=size(b%args).or.a%detached) return
        if (a%frame_id/=b%frame_id.or.(allocated(a%others).neqv.allocated(b%others))) return
        if (allocated(a%others)) then
            if (size(a%others)/=size(b%others)) return
            if (any(a%others/=b%others)) return
        end if
        if (a%selector/=b%selector.or.any(a%parameters/=b%parameters)) return
        if (allocated(a%layout)) then
            if (.not.same_sketch(a%layout,b%layout)) return
        end if
        if (allocated(a%joins)) then
            if (.not.same_joins(a%joins,b%joins)) return
        end if
        if (allocated(a%placement)) then
            associate(x=>a%placement,y=>b%placement)
                if (x%mode/=y%mode.or.x%copies/=y%copies.or.x%spacing/=y%spacing.or.x%angle/=y%angle) return
                if (any(x%origin/=y%origin).or.any(x%direction/=y%direction)) return
            end associate
        end if
        if (allocated(a%frame)) then
            if (any(a%frame%origin/=b%frame%origin).or.any(a%frame%axes/=b%frame%axes)) return
        end if
        do i=1,size(a%args)
            if (allocated(a%args(i)%text).neqv.allocated(b%args(i)%text)) return
            if (allocated(a%args(i)%text)) then
                if (a%args(i)%text/=b%args(i)%text) return
            else
                if (a%args(i)%code(1)%number%value/=b%args(i)%code(1)%number%value) return
            end if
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

    subroutine finish_edit(self,edits,old_count,error,changed)
        class(parametric_model), intent(inout) :: self
        type(edit), intent(inout) :: edits(:)
        integer, value, intent(in) :: old_count
        character(:), allocatable, intent(inout) :: error
        integer, allocatable, optional, intent(out) :: changed(:)
        type(id_list) :: affected
        integer :: i,id
        if (present(changed)) allocate(changed(0))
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
                if (present(changed)) then
                    associate(ids=>affected%ids(:affected%count))
                        changed=pack(ids,self%nodes(ids)%revision==self%generation)
                    end associate
                end if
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
        call fail(self,error,1684,'parametric_model', &
            'Correct the definition or its dependencies and retry.')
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
                call self%err%set( &
                    code=1620, &
                    category='design', &
                    location='set_parameters', &
                    message='The definitions form a circular dependency.', &
                    suggestion='Remove one reference in the cycle or replace it with an independent parameter.', &
                    severity=debug_error)
                return
            end if
        end do
    end subroutine

    subroutine regenerate(self,affected,error)
        class(parametric_model), intent(inout) :: self
        type(id_list), intent(inout) :: affected
        character(:), allocatable, intent(out) :: error
        type(previous_result), allocatable :: saved(:)
        integer, allocatable :: order(:)
        integer :: done,rebuilt

        call regeneration_order(self,affected,order,error)
        if (len(error)/=0) return
        allocate(saved(size(order)))
        call evaluate_order(self,order,saved,done,rebuilt,error)
        if (len(error)/=0) then
            call restore_results(self,order(:done),saved)
            return
        end if
        self%evaluated=size(order)
        self%rebuilt=rebuilt
    end subroutine

    ! Both edits and parameter studies evaluate the same ordered definitions.
    ! Only replaced outputs move into saved. A successful edit keeps the new
    ! outputs, while a study restores the originals after each observation.
    subroutine evaluate_order(self,order,saved,done,rebuilt,error)
        class(parametric_model), intent(inout) :: self
        integer, intent(in) :: order(:)
        type(previous_result), intent(inout) :: saved(:)
        integer, intent(out) :: done,rebuilt
        character(:), allocatable, intent(out) :: error
        type(geometry), allocatable :: output
        type(debug) :: issue
        integer :: i,j,id
        type(quantity) :: value

        error=''
        rebuilt=0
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
                    call evaluate_expression(item%rule%args(1),self%numbers,value,error,self%err)
                    if (len(error)/=0) exit
                    self%numbers(id)=value
                else
                    call build_output(self,id,output,error,issue)
                    if (issue%has_error()) self%err=issue
                    if (len(error)/=0) then
                        if (allocated(output).and..not.issue%has_error()) then
                            if (allocated(output%curve)) then
                                if (output%curve%err%has_error()) self%err=output%curve%err
                            else if (allocated(output%surface)) then
                                if (output%surface%err%has_error()) self%err=output%surface%err
                            else if (allocated(output%volume)) then
                                if (output%volume%err%has_error()) self%err=output%volume%err
                            end if
                            if (self%err%has_error()) error=trim(self%err%get_message())
                        end if
                        exit
                    end if
                    if (.not.allocated(output)) cycle
                    if (allocated(item%output).and.item%users%count>0) then
                        if (dimension(item%output)/=dimension(output)) then
                            error='Changing output dimension would invalidate existing references.'
                            exit
                        end if
                        do j=1,item%users%count
                            associate(user=>self%nodes(item%users%ids(j))%rule)
                                if (.not.any(user%op==[control,weight,fillet,chamfer,sketch_edge])) cycle
                                if (any(control_layout(item%output)/=control_layout(output))) then
                                    error='Control layout changed. Reattach '//self%name(item%users%ids(j))//' first.'
                                    exit
                                end if
                            end associate
                        end do
                        if (len(error)/=0) exit
                    end if
                    call move_alloc(item%output,saved(i)%output)
                    call move_alloc(output,item%output)
                    if (dimension(item%output)>0.or.allocated(item%output%group)) rebuilt=rebuilt+1
                end if
                item%revision=self%generation+1
            end associate
        end do
        done=i-1
        if (len(error)/=0) error=self%names%label(order(i))//' - '//error
    end subroutine

    subroutine restore_results(self,order,saved)
        class(parametric_model), intent(inout) :: self
        integer, intent(in) :: order(:)
        type(previous_result), intent(inout) :: saved(:)
        integer :: j,id

        do j=1,size(order)
            id=order(j)
            if (self%nodes(id)%revision<=self%generation) cycle
            self%nodes(id)%revision=saved(j)%revision
            self%numbers(id)=saved(j)%number
            if (.not.self%nodes(id)%rule%detached) call move_alloc(saved(j)%output,self%nodes(id)%output)
        end do
    end subroutine


    !> Vary a driving literal in model units or radians. Return one scalar
    !! per input in the given order, or no array if any case is invalid.
    subroutine sweep_single(self,parameter,values,target,results,axis,vertex,ngauss)
        class(parametric_model), intent(inout) :: self
        character(*), intent(in) :: parameter,target
        real(rk), intent(in) :: values(:)
        real(rk), allocatable, intent(out) :: results(:)
        integer, optional, intent(in) :: axis,vertex,ngauss
        type(design_response) :: request(1)
        real(rk), allocatable :: table(:,:)

        request(1)%name=target
        if (present(axis)) request(1)%axis=axis
        if (present(vertex)) request(1)%vertex=vertex
        if (present(ngauss)) request(1)%ngauss=ngauss
        call self%sweep_table([parameter],reshape(values,[size(values),1]),request,table)
        if (self%err%ok) results=table(:,1)
    end subroutine

    !> Each row of samples is a simultaneous setting of the named parameters.
    !! Each column of results corresponds to one requested design_response.
    !! Reuse one evaluation order and one rollback buffer for all rows.
    subroutine sweep_table(self,parameters,samples,targets,results)
        class(parametric_model), intent(inout) :: self
        character(*), intent(in) :: parameters(:)
        real(rk), intent(in) :: samples(:,:)
        type(design_response), intent(in) :: targets(:)
        real(rk), allocatable, intent(out) :: results(:,:)
        type(previous_result), allocatable :: saved(:)
        integer, allocatable :: order(:)
        integer :: drivers(size(parameters)),ids(size(targets)),i
        real(rk) :: original(size(parameters))
        character(:), allocatable :: error
        character(24) :: row

        if (.not.self%err%ok) return
        if (size(samples,1)==0.or.size(samples,2)/=size(parameters)) then
            call fail(self,'Supply sample rows with one column per driving parameter.',1664,'design_sweep', &
                'Match the sample columns to the driving parameters.')
            return
        end if
        call study_inputs(self,parameters,targets,drivers,ids)
        if (.not.self%err%ok) return
        call study_order(self,drivers,ids,order)
        if (.not.self%err%ok) return
        original=self%numbers(drivers)%value
        allocate(saved(size(order)),results(size(samples,1),size(ids)))
        do i=1,size(samples,1)
            if (i>1) then
                if (all(samples(i,:)==samples(i-1,:))) then
                    results(i,:)=results(i-1,:)
                    cycle
                end if
            end if
            call observe(self,drivers,original,samples(i,:),order,saved,targets,ids,results(i,:),error)
            if (len(error)==0) cycle
            deallocate(results)
            write(row,'(i0)') i
            call fail(self,'Sample '//trim(row)//' - '//error,1665,'design_sweep', &
                'Check the driving values at the failed sample.')
            return
        end do
    end subroutine

    !> Numerical total derivative of one result with respect to a driving
    !! literal. Step is the outer half-width in model units or radians.
    subroutine sensitivity_single(self,parameter,target,derivative,step,axis,vertex,ngauss)
        class(parametric_model), intent(inout) :: self
        character(*), intent(in) :: parameter,target
        real(rk), intent(out) :: derivative
        real(rk), optional, intent(in) :: step
        integer, optional, intent(in) :: axis,vertex,ngauss
        type(design_response) :: request(1)
        real(rk), allocatable :: jacobian(:,:)

        derivative=0
        request(1)%name=target
        if (present(axis)) request(1)%axis=axis
        if (present(vertex)) request(1)%vertex=vertex
        if (present(ngauss)) request(1)%ngauss=ngauss
        if (present(step)) then
            call self%sensitivity_table([parameter],request,jacobian,[step])
        else
            call self%sensitivity_table([parameter],request,jacobian)
        end if
        if (self%err%ok) derivative=jacobian(1,1)
    end subroutine

    !> Rows index responses, columns index drivers. Central differences
    !! at h and h/2 include the effect of solving the constraints. Only
    !! continuous drivers with valid samples on both sides are suitable.
    subroutine sensitivity_table(self,parameters,targets,jacobian,steps)
        class(parametric_model), intent(inout) :: self
        character(*), intent(in) :: parameters(:)
        type(design_response), intent(in) :: targets(:)
        real(rk), allocatable, intent(out) :: jacobian(:,:)
        real(rk), optional, intent(in) :: steps(:)
        type(previous_result), allocatable :: saved(:)
        integer, allocatable :: order(:)
        integer :: drivers(size(parameters)),ids(size(targets)),i,j,k
        real(rk) :: x,h,trial(4),baseline(size(ids)),values(size(ids),4)
        character(:), allocatable :: error

        if (.not.self%err%ok) return
        if (present(steps)) then
            if (size(steps)/=size(parameters)) then
                call fail(self,'Supply one sensitivity step per driving parameter.',1666,'sensitivity', &
                    'Match the steps to the driving parameters.')
                return
            end if
        end if
        call study_inputs(self,parameters,targets,drivers,ids)
        if (.not.self%err%ok) return
        call read_responses(self,targets,ids,baseline,error)
        if (len(error)/=0) then
            call fail(self,error,1685,'sensitivity', &
                'Check the baseline response and quadrature order.')
            return
        end if
        allocate(jacobian(size(ids),size(drivers)))
        do j=1,size(drivers)
            x=self%numbers(drivers(j))%value
            h=epsilon(x)**0.2_rk*merge(abs(x),1.0_rk,x/=0)
            if (present(steps)) h=steps(j)
            error='Choose a finite, positive and representable sensitivity step.'
            if (.not.ieee_is_finite(h)) exit
            if (h<=spacing(x).or.h>huge(x)-abs(x)) exit
            ! Use a symmetric representable interval even when the user
            ! step is only a few spacings of a large driving value.
            if (h<abs(x)) h=2*((abs(x)+h/2)-abs(x))
            if (h>huge(x)-abs(x)) exit
            trial=[x-h,x-h/2,x+h/2,x+h]
            if (any(trial(2:)<=trial(:3)).or.trial(2)>=x.or.trial(3)<=x) exit
            call study_order(self,drivers(j:j),ids,order)
            if (.not.self%err%ok) then
                deallocate(jacobian)
                return
            end if
            allocate(saved(size(order)))
            do k=1,4
                call observe(self,drivers(j:j),[x],trial(k:k),order,saved,targets,ids,values(:,k),error,baseline)
                if (len(error)/=0) exit
            end do
            deallocate(saved)
            if (len(error)/=0) exit
            do i=1,size(ids)
                call differentiate(baseline(i),values(i,:),h,jacobian(i,j),error)
                if (len(error)/=0) then
                    error=targets(i)%name//' - '//error
                    exit
                end if
            end do
            if (len(error)/=0) exit
        end do
        if (len(error)>0) then
            deallocate(jacobian)
            call fail(self,'Sensitivity to '//trim(parameters(j))//' - '//error,1667,'sensitivity', &
                'Check the step and the response on both sides.')
        end if
    end subroutine

    ! Combine the two central slopes to remove their leading O(h**2)
    ! error. Check one-sided agreement so a cusp such as abs(0) does
    ! not silently return a zero derivative.
    subroutine differentiate(base,values,h,slope,error)
        real(rk), intent(in) :: base,values(:),h
        real(rk), intent(out) :: slope
        character(:), allocatable, intent(out) :: error
        real(rk) :: delta(4),left,right,scale,roundoff

        error='Derivative exceeds the numerical range.'
        scale=max(abs(base),maxval(abs(values)))
        if (scale<=huge(h)/32) then
            delta=values-base
            roundoff=2048*epsilon(h)*scale
            scale=1
        else
            delta=values/scale-base/scale
            roundoff=2048*epsilon(h)
        end if
        left=delta(1)-4*delta(2)
        right=4*delta(3)-delta(4)
        ! At a smooth extremum the one-sided gap shrinks as h shrinks.
        ! Compare it with the change in each side under step halving.
        if (abs(left-right)>max(roundoff,abs(delta(1)-2*delta(2))+abs(delta(4)-2*delta(3)))) then
            error='One-sided sensitivities disagree. Check the step and solution branch.'
            return
        end if
        slope=(8*(delta(3)-delta(2))-(delta(4)-delta(1)))/6
        if (h<1) then
            if (abs(slope)>huge(h)*h) return
        end if
        slope=slope/h
        if (abs(slope)>huge(h)/scale) return
        slope=slope*scale
        error=''
    end subroutine

    subroutine study_inputs(self,parameters,targets,drivers,ids)
        class(parametric_model), intent(inout) :: self
        character(*), intent(in) :: parameters(:)
        type(design_response), intent(in) :: targets(:)
        integer, intent(out) :: drivers(:),ids(:)
        integer :: i,id
        character(:), allocatable :: error

        if (size(parameters)==0.or.size(targets)==0) then
            call fail(self,'Choose at least one driver and one response.',1668,'design_sweep', &
                'Provide one or more drivers and responses.')
            return
        end if
        do i=1,size(parameters)
            id=self%id(parameters(i))
            if (id>0) then
                if (self%nodes(id)%rule%op==scalar) then
                    if (.not.self%nodes(id)%rule%args(1)%editable) id=0
                else
                    id=0
                end if
            end if
            if (id==0) then
                call fail(self,'Expected a driving literal for '//trim(parameters(i)),1669,'design_sweep', &
                    'Choose an independent numerical parameter.')
                return
            end if
            drivers(i)=id
        end do
        if (size(drivers)>1) then
            do i=1,size(drivers)
                if (self%nodes(drivers(i))%pending==0) exit
                self%nodes(drivers(i))%pending=0
            end do
            self%nodes(drivers(:i-1))%pending=-1
            if (i<=size(drivers)) then
                call fail(self,'Repeated driving parameter '//trim(parameters(i)),1670,'design_sweep', &
                    'List each driver only once.')
                return
            end if
        end if
        do i=1,size(targets)
            if (.not.allocated(targets(i)%name)) then
                call fail(self,'Supply a response name.',1671,'design_sweep', &
                    'Name the quantity to measure.')
                return
            end if
            ids(i)=self%id(targets(i)%name)
            if (ids(i)==0) then
                call fail(self,'Unknown response '//targets(i)%name,1672,'design_sweep', &
                    'Choose an existing parameter or feature.')
                return
            end if
            call check_response(self%nodes(ids(i)),targets(i),error)
            if (len(error)==0) cycle
            call fail(self,targets(i)%name//' - '//error,1673,'design_sweep', &
                'Match the coordinate or quadrature options to the response.')
            return
        end do
    end subroutine

    ! Validate selectors before a sample can trigger any geometry work.
    subroutine check_response(item,r,error)
        type(node), intent(in) :: item
        type(design_response), intent(in) :: r
        character(:), allocatable, intent(out) :: error

        error=''
        associate(rule=>item%rule)
            if (r%ngauss<0.or.(r%ngauss>0.and.(rule%op==scalar.or.r%axis/=0.or.r%vertex/=0))) then
                error='Quadrature order applies to measures only and must be nonnegative.'
            else if (rule%op==scalar) then
                if (r%axis/=0.or.r%vertex/=0) error='Parameters have no coordinate axes.'
            else if (r%vertex/=0) then
                if (rule%op/=sketch.or.r%vertex<1.or.r%vertex>rule%selector) then
                    error='Choose an existing vertex of a sketch.'
                else if (r%axis<1.or.r%axis>rule%layout%ndim) then
                    error='Choose a local sketch coordinate.'
                end if
            else if (r%axis/=0) then
                if (r%axis<1.or.r%axis>3.or..not.any(rule%op==[point,location,boundary]).or. &
                    dimension(item%output)/=0) error='Choose a point and a world axis from 1 to 3.'
            else if (dimension(item%output)==0.and..not.allocated(item%output%group)) then
                error='Select a parameter, coordinate, curve, surface, volume or assembly.'
            end if
        end associate
    end subroutine

    ! Sort once, then walk backwards from the requested results. Only
    ! definitions on paths from a driver to a response need evaluation.
    subroutine study_order(self,drivers,ids,order)
        class(parametric_model), intent(inout) :: self
        integer, intent(in) :: drivers(:),ids(:)
        integer, allocatable, intent(out) :: order(:)
        type(id_list) :: affected
        character(:), allocatable :: error
        integer :: i,j,id,parent,n

        do i=1,size(drivers)
            call affected%append(drivers(i))
            self%nodes(drivers(i))%pending=0
        end do
        call regeneration_order(self,affected,order,error)
        if (len(error)==0) then
            do i=1,size(ids)
                if (self%nodes(ids(i))%pending==0) self%nodes(ids(i))%pending=1
            end do
            n=size(order)
            ! Editable literals have no parents, so they lead the order.
            do i=size(order),size(drivers)+1,-1
                id=order(i)
                if (self%nodes(id)%pending==0) cycle
                associate(parents=>self%nodes(id)%rule%parents)
                    do j=1,size(parents)
                        parent=parents(j)
                        if (self%nodes(parent)%pending==0) self%nodes(parent)%pending=1
                    end do
                end associate
                order(n)=id
                n=n-1
            end do
            order=order(n+1:)
        end if
        do i=1,affected%count
            self%nodes(affected%ids(i))%pending=-1
        end do
        if (len(error)/=0) call fail(self,error,1620,'set_parameters', &
            'Remove a circular reference.')
    end subroutine

    subroutine observe(self,drivers,original,sample,order,saved,targets,ids,result,error,baseline)
        class(parametric_model), intent(inout) :: self
        integer, intent(in) :: drivers(:),order(:),ids(:)
        real(rk), intent(in) :: original(:),sample(:)
        type(previous_result), intent(inout) :: saved(:)
        type(design_response), intent(in) :: targets(:)
        real(rk), intent(out) :: result(:)
        character(:), allocatable, intent(out) :: error
        real(rk), optional, intent(in) :: baseline(:)
        integer :: done,rebuilt

        error='Use finite parameter values.'
        if (.not.all(ieee_is_finite(sample))) return
        if (all(sample==original)) then
            call read_responses(self,targets,ids,result,error)
            return
        end if
        self%numbers(drivers)%value=sample
        call evaluate_order(self,order,saved,done,rebuilt,error)
        if (len(error)==0) call read_responses(self,targets,ids,result,error,baseline)
        call restore_results(self,order(:done),saved)
        self%numbers(drivers)%value=original
    end subroutine

    subroutine read_responses(self,targets,ids,result,error,baseline)
        class(parametric_model), intent(inout) :: self
        type(design_response), intent(in) :: targets(:)
        integer, intent(in) :: ids(:)
        real(rk), intent(out) :: result(:)
        character(:), allocatable, intent(out) :: error
        real(rk), optional, intent(in) :: baseline(:)
        real(rk) :: xyz(3)
        integer :: i,id

        error=''
        do i=1,size(ids)
            id=ids(i)
            associate(item=>self%nodes(id),r=>targets(i))
                if (item%rule%op==scalar) then
                    result(i)=self%numbers(id)%value
                else if (present(baseline).and.item%revision<=self%generation) then
                    ! An independent or unchanged feature needs no new quadrature.
                    result(i)=baseline(i)
                else if (r%vertex/=0) then
                    xyz=item%output%frame%point_to_local(item%output%curve%get_Xc(r%vertex))
                    result(i)=xyz(r%axis)
                else if (r%axis/=0) then
                    result(i)=item%output%frame%origin(r%axis)
                else
                    call measure_geometry(item%output,r%ngauss,result(i),error,self%err)
                end if
            end associate
            if (len(error)==0) then
                if (.not.ieee_is_finite(result(i))) error='Non-finite response.'
            end if
            if (len(error)/=0) then
                error=targets(i)%name//' - '//error
                return
            end if
        end do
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

    !> Reuse Core's exact constructors. An unchanged derived dimension
    !! (for example a clamped radius) can keep its existing geometry.
    function extrusion_vector(body) result(vector)
        type(geometry), intent(in) :: body
        real(rk) :: vector(3),axis(3)
        vector=body%frame%axes(:,3)
        if (allocated(body%extra_values)) then
            axis=[body%lengths(2:),body%extra_values(1)]
            if (all(axis==0)) then
                vector=0
                return
            end if
            axis=axis/maxval(abs(axis))
            vector=body%frame%vector_to_world(axis/norm2(axis))
        end if
        vector=body%lengths(1)*vector
    end function

    subroutine build_output(self,id,output,error,issue)
        type(debug), intent(out) :: issue
        class(parametric_model), intent(in) :: self
        integer, intent(in) :: id
        type(geometry), allocatable, intent(out) :: output
        character(:), allocatable, intent(out) :: error
        type(quantity) :: q
        real(rk) :: lengths(3),vector(3),normal(3),x(size(self%nodes(id)%rule%args))
        integer :: i,parent,n
        type(coordinate_frame) :: frame
        logical :: changed,valid,angular

        error=''
        lengths=0
        associate(item=>self%nodes(id),rule=>self%nodes(id)%rule)
            do i=1,size(rule%args)
                call evaluate_expression(rule%args(i),self%numbers,q,error,issue)
                if (len(error)/=0) return
                angular=.false.
                if (rule%op==sketch) then
                    n=rule%layout%ndim*rule%selector
                    if (i>n) angular=rule%layout%angular(i-n)
                end if
                call check_input(rule%op,i,q%value,q%powers,error,rule%selector,angular)
                if (rule%op==pattern.and.i>=2.and.i<=4) then
                    if (rule%placement%mode/=linear_pattern.and.any(q%powers/=0)) error='Use a dimensionless direction.'
                end if
                if (len(error)/=0) then
                    call issue%set( &
                        code=1687, &
                        category='design', &
                        location='parametric_model', &
                        message=error, &
                        suggestion='Match the units, sign and integer requirements of this feature input.', &
                        severity=debug_error)
                    return
                end if
                x(i)=q%value
            end do
            n=min(3,size(x))
            lengths(:n)=x(:n)
            parent=rule%source
            changed=item%editing.or..not.allocated(item%output)
            if (parent>0) changed=changed.or.self%nodes(parent)%revision>self%generation
            if (rule%frame_id>0) changed=changed.or.self%nodes(rule%frame_id)%revision>self%generation
            if (allocated(rule%others)) then
                do i=1,size(rule%others)
                    if (self%nodes(rule%others(i))%revision>self%generation) changed=.true.
                end do
            end if
            if (.not.changed) then
                if (all(lengths==item%output%lengths)) then
                    if (size(x)<=3) return
                    if (all(x(4:)==item%output%extra_values)) return
                end if
            end if
            allocate(output)
            output%lengths=lengths
            if (size(x)>3) output%extra_values=x(4:)
            if (parent>0) then
                if (self%nodes(parent)%rule%op==pattern.and.rule%op/=instance) then
                    error='Ambiguous pattern reference. Select one instance by index.'
                    return
                end if
                if (any(rule%op==[rectangle,circle,box,location,polyline,arc,cylinder,tube,sketch]).and. &
                    self%nodes(parent)%rule%op/=work_frame) then
                    error='Use a named working frame for placement.'
                    return
                end if
                if (allocated(self%nodes(parent)%output%mesh)) then
                    error='Select the source geometry of the mesh.'
                    return
                end if
                if (allocated(self%nodes(parent)%output%group)) then
                    if (.not.any(rule%op==[member_patch,meshing]).and. &
                        .not.(any(rule%op==[control,weight]).and.allocated(rule%others))) then
                        error='Choose a specific assembly member first.'
                        return
                    end if
                end if
                output%frame=self%nodes(parent)%output%frame
            else
                output%frame=rule%frame
            end if
            if (rule%op/=pattern) frame=output%frame
            if (rule%frame_id>0) frame=self%nodes(rule%frame_id)%output%frame
            if (any(rule%op==[control,weight]).and.allocated(rule%others)) then
                call build_group_result(self,rule,x,output,error,issue)
                return
            end if
            select case(rule%op)
            case(sketch)
                call build_sketch(rule%layout,rule%selector,x,output,error,issue)
            case(sketch_edge)
                call select_sketch_edge(self%nodes(parent)%output,rule%selector,output,error)
            case(assembly)
                call build_group(self,id,output,error,issue)
                return
            case(member_patch,meshing)
                call build_group_result(self,rule,x,output,error,issue)
                return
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
                call resolve_pattern(rule%placement,x,frame,output,error,issue)
                return
            case(instance)
                if (self%nodes(parent)%rule%op/=pattern) then
                    error='Select an instance of a named pattern.'
                    return
                end if
                call place_copy(self%nodes(self%nodes(parent)%rule%source)%output, &
                    self%nodes(parent)%output%placement,rule%selector,output,error,issue)
            case(rectangle,circle,box,location,polyline,arc,cylinder,tube)
                if (rule%frame_id>0) then
                    output%frame%origin=frame%point_to_world(rule%frame%origin)
                    output%frame%axes=matmul(frame%axes,rule%frame%axes)
                end if
                call build_primitive(rule%op,x,output,error)
                if (rule%op==location) return
            case(revolution,fillet,chamfer)
                call construct_profile(rule%op,rule%selector,x,self%nodes(parent)%output,frame,output,error)
            case(sweeping)
                call construct_profile(rule%op,rule%selector,x,self%nodes(parent)%output,frame,output,error, &
                    self%nodes(rule%others(1))%output)
            case(lofting,filling)
                call build_sections(self,rule,x,output,error)
            case(translation,rotation,scaling,reflection,affine)
                call transform_shape(rule%op,x,self%nodes(parent)%output,frame,output,error,issue)
            case(refinement,insertion,subdivision,extraction,section,control,weight,deformation)
                call edit_shape(rule%op,rule%selector,x,self%nodes(parent)%output,frame,output,error,issue)
            case(extrusion)
                vector=extrusion_vector(output)
                associate(profile=>self%nodes(parent)%output)
                    if (allocated(profile%curve)) then
                        output%surface=extrude(profile%curve,vector)
                    else if (allocated(profile%surface)) then
                        if (.not.any(self%nodes(parent)%rule%op==[rectangle,end_face])) then
                            call profile%surface%plane_normal(normal,valid)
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
                    output%frame%origin=body%frame%origin+extrusion_vector(body)
                end associate
            case default
                error='Unsupported construction operation.'
                return
            end select
        end associate
        if (len(error)/=0) return
        valid=.false.
        if (allocated(output%curve)) valid=output%curve%err%ok.and.output%curve%is_valid()
        if (allocated(output%surface)) valid=output%surface%err%ok.and.output%surface%is_valid()
        if (allocated(output%volume)) valid=output%volume%err%ok.and.output%volume%is_valid()
        if (.not.valid) error='Construction returned invalid NURBS geometry.'
    end subroutine


    subroutine build_group(self,id,output,error,issue)
        type(debug), intent(out) :: issue
        class(parametric_model), intent(in) :: self
        integer, intent(in) :: id
        type(geometry), intent(inout) :: output
        character(:), allocatable, intent(out) :: error
        integer :: i,d,n
        allocate(output%group)
        associate(rule=>self%nodes(id)%rule,g=>output%group)
            n=1+size(rule%others)
            if (size(rule%parents)/=n) then
                error='An assembly needs distinct, named members.'
                call group_error(issue,1467,'assembly',error,'Use each member only once in the assembly.')
                return
            end if
            g%definition_id=id
            g%members=[rule%source,rule%others]
            d=dimension(self%nodes(rule%source)%output)
            if (d==0) then
                error='The selected member does not produce a patch.'
                call group_error(issue,1468,'assembly',error,'Select a curve, surface or volume definition.')
                return
            end if
            select case(d)
            case(1)
                allocate(g%curves)
            case(2)
                allocate(g%surfaces)
            case default
                allocate(g%volumes)
            end select
            do i=1,n
                associate(body=>self%nodes(g%members(i))%output)
                    if (dimension(body)/=d) then
                        error='Assembly members must be all curves, all surfaces or all volumes.'
                        call group_error(issue,1469,'assembly',error,'Select members of one rank.')
                        return
                    end if
                    select case(d)
                    case(1)
                        call g%curves%add_patch(body%curve)
                        if (g%curves%err%has_error()) then
                            issue=g%curves%err
                            error=trim(issue%get_message())
                            return
                        end if
                    case(2)
                        call g%surfaces%add_patch(body%surface)
                        if (g%surfaces%err%has_error()) then
                            issue=g%surfaces%err
                            error=trim(issue%get_message())
                            return
                        end if
                    case default
                        call g%volumes%add_patch(body%volume)
                        if (g%volumes%err%has_error()) then
                            issue=g%volumes%err
                            error=trim(issue%get_message())
                            return
                        end if
                    end select
                end associate
            end do
            call g%connect(rule%joins,error,issue)
        end associate
    end subroutine

    subroutine build_group_result(self,rule,x,output,error,issue)
        type(debug), intent(out) :: issue
        class(parametric_model), intent(in) :: self
        type(definition), intent(in) :: rule
        real(rk), intent(in) :: x(:)
        type(geometry), intent(inout) :: output
        character(:), allocatable, intent(out) :: error
        integer :: member,part
        type(coordinate_frame) :: frame
        real(rk) :: values(size(x))

        error='Choose a connected assembly as the source.'
        if (.not.allocated(self%nodes(rule%source)%output%group)) return
        associate(g=>self%nodes(rule%source)%output%group)
            if (rule%op==meshing) then
                allocate(output%mesh)
                call g%sample(self%nodes(g%definition_id)%rule%joins,rule%selector==1,x,output%mesh,error,issue)
                return
            end if
            member=rule%others(1)
            part=findloc(g%members,member,dim=1)
            if (part==0) then
                call group_error(issue,1476,'assembly','The referenced patch is no longer an assembly member.', &
                    'Reattach the missing member before editing.')
                error='Missing assembly member '//self%name(member)//'. Reattach it before editing.'
                return
            end if
            frame=self%nodes(member)%output%frame
            if (rule%op==member_patch) then
                output%frame=frame
                if (allocated(g%curves)) output%curve=g%curves%get_patch(part)
                if (allocated(g%surfaces)) output%surface=g%surfaces%get_patch(part)
                if (allocated(g%volumes)) output%volume=g%volumes%get_patch(part)
                error=''
                return
            end if
            if (rule%frame_id>0) frame=self%nodes(rule%frame_id)%output%frame
            values=x
            if (rule%op==control) values=frame%vector_to_world(x)
            allocate(output%group)
            call g%edit_control(part,rule%selector,values,self%nodes(g%definition_id)%rule%joins,output%group,error,issue)
            output%group%definition_id=g%definition_id
        end associate
    end subroutine

    subroutine build_sections(self,rule,x,output,error)
        class(parametric_model), intent(in) :: self
        type(definition), intent(in) :: rule
        real(rk), intent(in) :: x(:)
        type(geometry), intent(inout) :: output
        character(:), allocatable, intent(out) :: error
        type(nurbs_curve), allocatable :: curves(:)
        type(nurbs_surface), allocatable :: surfaces(:)
        integer :: i,n,rank,ids(1+size(rule%others))

        ids=[rule%source,rule%others]
        n=size(ids)
        rank=dimension(self%nodes(ids(1))%output)
        error='Use only curves or only surfaces as sections.'
        if (rank/=1.and.rank/=2) return
        do i=2,n
            if (dimension(self%nodes(ids(i))%output)/=rank) return
        end do
        if (rank==1) then
            allocate(curves(n),output%surface)
            do i=1,n
                curves(i)=self%nodes(ids(i))%output%curve
            end do
            if (rule%op==lofting) then
                call loft_matched_checked(curves,degree=int(x(1)),result=output%surface,detail=error)
            else
                call fill_matched_checked(curves,output%surface,error,auto_arrange=.true.)
            end if
        else
            allocate(surfaces(n),output%volume)
            do i=1,n
                surfaces(i)=self%nodes(ids(i))%output%surface
            end do
            if (rule%op==lofting) then
                call loft_matched_checked(surfaces,degree=int(x(1)),result=output%volume,detail=error)
            else
                call fill_matched_checked(surfaces,output%volume,error,auto_arrange=.true.)
            end if
        end if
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
        call fail(self,'Expected a curve named '//trim(name),1674,'get_curve', &
            'Choose an existing curve feature.')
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
        call fail(self,'Expected a surface named '//trim(name),1675,'get_surface', &
            'Choose an existing surface feature.')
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
        call fail(self,'Expected a volume named '//trim(name),1676,'get_volume', &
            'Choose an existing volume feature.')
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
        integer :: status,i,n
        integer,allocatable :: ids(:),map(:)
        if (.not.self%err%ok) return
        allocate(ids(self%count),map(0:self%count),source=0)
        n=0
        do i=1,self%count
            if (.not.self%names%active(i)) cycle
            n=n+1
            ids(n)=i
            map(i)=n
        end do
        call write_rules(self,unit,ids(:n),map,status)
        if (status/=0) call fail(self,'Could not write the design stream.',1677,'write_design', &
            'Check the output unit and available storage.')
    end subroutine

    !> Copy only the requested outputs and their transitive inputs, once each.
    !! Return original handles in stream order so clients can remap bindings.
    subroutine write_branch(self,unit,roots,ids,status)
        class(parametric_model),intent(in) :: self
        integer,intent(in) :: unit,roots(:)
        integer,allocatable,intent(out) :: ids(:)
        integer,intent(out) :: status
        integer,allocatable :: map(:)
        integer :: i

        call self%branch_ids(roots,ids,status)
        if (status/=0) return
        allocate(map(0:self%count),source=0)
        map(ids)=[(i,i=1,size(ids))]
        call write_rules(self,unit,ids,map,status)
    end subroutine

    !> Return all transitive inputs and outputs once, in checkpoint order.
    subroutine branch_ids(self,roots,ids,status)
        class(parametric_model),intent(in) :: self
        integer,intent(in) :: roots(:)
        integer,allocatable,intent(out) :: ids(:)
        integer,intent(out) :: status
        logical,allocatable :: selected(:)
        integer,allocatable :: queue(:)
        integer :: i,j,k,n
        status=1
        if (.not.self%err%ok.or.any(roots<1).or.any(roots>self%count)) return
        allocate(selected(self%count),source=.false.)
        allocate(queue(self%count))
        n=0
        do i=1,size(roots)
            if (.not.self%names%active(roots(i))) return
            call enqueue(roots(i))
        end do
        k=1
        do while(k<=n)
            associate(parents=>self%nodes(queue(k))%rule%parents)
                do j=1,size(parents)
                    call enqueue(parents(j))
                end do
            end associate
            k=k+1
        end do
        allocate(ids(n))
        j=0
        do i=1,self%count
            if (.not.selected(i)) cycle
            j=j+1
            ids(j)=i
        end do
        status=0
    contains
        subroutine enqueue(id)
            integer,intent(in) :: id
            if (selected(id)) return
            selected(id)=.true.
            n=n+1
            queue(n)=id
        end subroutine
    end subroutine

    subroutine write_rules(self,unit,ids,map,status)
        class(parametric_model),intent(in) :: self
        integer,intent(in) :: unit,ids(:),map(0:)
        integer,intent(out) :: status
        integer :: i,j,k,op,others,flags
        character(:),allocatable :: label,formula
        write(unit,iostat=status) signature,storage_size(0.0_rk),precision(0.0_rk),self%unit,size(ids)
        do k=1,size(ids)
            i=ids(k)
            if (status/=0) exit
            label=self%name(i)
            associate(rule=>self%nodes(i)%rule)
                op=rule%op
                if (allocated(self%nodes(i)%suspended)) op=instance
                others=0
                if (allocated(rule%others)) others=size(rule%others)
                write(unit,iostat=status) len(label),label,op,map(rule%source),rule%selector,merge(1,0,rule%detached), &
                    map(rule%frame_id),others,size(rule%args)
                if (status==0.and.others>0) write(unit,iostat=status) map(rule%others)
            end associate
        end do
        do k=1,size(ids)
            i=ids(k)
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
                else if (rule%op==assembly) then
                    call write_joins(unit,rule%joins,status)
                else if (rule%op==pattern) then
                    write(unit,iostat=status) rule%placement
                end if
                if (status/=0) exit
                if (rule%op==sketch) then
                    ! Bit zero closes the curve. Bit one enables XYZ coordinates.
                    flags=merge(1,0,rule%layout%closed)+2*(rule%layout%ndim-2)
                    write(unit,iostat=status) flags,size(rule%layout%rules),rule%layout%rules
                    if (status/=0) exit
                end if
                do j=1,size(rule%args)
                    if (status/=0) exit
                    if (allocated(rule%args(j)%text)) then
                        formula=rule%args(j)%text
                    else if (rule%op==scalar) then
                        formula=parameter_formula(self,i)
                    else
                        write(unit,iostat=status) 0,rule%args(j)%code(1)%number%value
                        if (status/=0) exit
                        cycle
                    end if
                    write(unit,iostat=status) len(formula),formula
                    if (status/=0) return
                end do
            end associate
        end do
    end subroutine

    !> Read into an empty model, or import with an optional prefix. Source
    !! handles are mapped to destination handles in id_map. Never bind a
    !! missing reference to a similarly named definition in the destination.
    subroutine read_design(self,unit,prefix,id_map,accept)
        class(parametric_model), intent(inout) :: self
        integer, intent(in) :: unit
        character(*), optional, intent(in) :: prefix
        integer, allocatable, optional, intent(out) :: id_map(:)
        procedure(accept_definition), optional :: accept
        type(parametric_model) :: incoming
        type(edit), allocatable :: changes(:)
        character(:), allocatable :: error,label,base
        integer :: old_count,i,j,id,n,last

        if (.not.self%err%ok) return
        self%evaluated=0
        self%rebuilt=0
        call decode_design(incoming,unit,error,accept)
        if (len(error)/=0) then
            if (incoming%err%has_error()) self%err=incoming%err
            call fail(self,error,1686,'read_design', &
                'Open a complete design stream with valid definitions.')
            return
        end if
        old_count=self%count
        n=incoming%count
        if (old_count>0.and.self%unit_scale/=incoming%unit_scale) then
            call fail(self,'Import requires matching model units.',1678,'read_design', &
                'Convert both models to the same units.')
            return
        end if
        base=''
        if (present(prefix)) base=trim(prefix)
        do i=1,n
            label=base//incoming%name(i)
            if (self%id(label)/=0.or.index(label,' ')==1) then
                call fail(self,'Choose a distinct name prefix for '//label,1679,'read_design', &
                    'Set a prefix that avoids existing definitions.')
                return
            end if
            if (incoming%nodes(i)%rule%op==scalar.and..not.valid_parameter_name(label)) then
                call fail(self,'Invalid imported parameter name '//label,1680,'read_design', &
                    'Choose a valid parameter name prefix.')
                return
            end if
        end do
        if (n>shiftr(huge(n),1)-old_count) then
            call fail(self,'Too many definitions for this model.',1681,'read_design', &
                'Import a smaller set of definitions.')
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
                    if (rule%frame_id>0) rule%frame_id=rule%frame_id+old_count
                    if (allocated(rule%others)) rule%others=rule%others+old_count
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
        self%unit_scale=incoming%unit_scale
        if (present(id_map)) id_map=[(old_count+i,i=1,n)]
    end subroutine

    ! Validate string sizes against the remaining stream before allocation.
    subroutine read_text(unit,text,status,number)
        integer, intent(in) :: unit
        character(:), allocatable, intent(out) :: text
        integer, intent(out) :: status
        real(rk), optional, intent(out) :: number
        integer :: n

        read(unit,iostat=status) n
        if (status/=0) return
        if (n==0.and.present(number)) then
            read(unit,iostat=status) number
        else
            status=1
            if (n<1.or..not.fits_stream(unit,int(n,int64))) return
            allocate(character(n) :: text,stat=status)
            if (status==0) read(unit,iostat=status) text
        end if
        if (status/=0) return
    end subroutine

    subroutine decode_design(model,unit,error,accept)
        procedure(accept_definition), optional :: accept
        type(parametric_model), intent(out) :: model
        integer, intent(in) :: unit
        character(:), allocatable, intent(out) :: error
        character(len(signature)) :: header
        character(:), allocatable :: label
        integer :: n,i,op,source,selector,frozen,id,status,bits,digits,others,frame_id
        integer, allocatable :: arity(:)

        error='Invalid or incomplete design stream.'
        read(unit,iostat=status) header,bits,digits,model%unit,n
        if (status/=0) return
        if (header/=signature.or.bits/=storage_size(0.0_rk).or.digits/=precision(0.0_rk)) return
        model%unit_scale=length_scale(model%unit)
        if (model%unit_scale<0.or.n<0.or.n>shiftr(huge(n),1)) return
        if (.not.fits_stream(unit,8_int64*n*(storage_size(n)/8))) return
        allocate(arity(n))
        do i=1,n
            call read_text(unit,label,status)
            if (status/=0) return
            if (index(label,' ')==1.or.model%id(label)/=0) return
            read(unit,iostat=status) op,source,selector,frozen,frame_id,others,arity(i)
            if (status/=0) return
            if (op<scalar.or.op>sketch_edge.or.source<0.or.source>n.or.frozen<0.or.frozen>1) return
            if (op==scalar.and.(source/=0.or..not.valid_parameter_name(label))) return
            if (frame_id<0.or.frame_id>n) return
            if (frame_id/=0.and.relative_placement(op).and.source/=0) return
            if (frame_id/=0.and..not.relative_placement(op).and..not.any(op==[pattern,revolution,sweeping,translation, &
                rotation,scaling,reflection,affine,control,deformation])) return
            if (frozen==1) then
                if (others/=0.or.arity(i)/=0.or.frame_id/=0) return
                if (source/=0.or..not.any(op==[end_face,boundary,point,work_frame,instance,member_patch,sketch_edge])) return
            else
                if (source==0.and.op/=sketch.and.(op>=revolution.or.any(op==[extrusion,end_face,boundary,point,pattern,instance]))) return
                if (.not.valid_layout(op,arity(i),others,selector)) return
            end if
            ! Hosts can reject unsupported constructions before regeneration.
            if (present(accept)) then
                if (.not.accept(i,op,source,frame_id,arity(i),frozen==1)) return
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
                rule%frame_id=frame_id
                if (others>0) then
                    if (.not.fits_stream(unit,int(others,int64)*(storage_size(n)/8))) return
                    allocate(rule%others(others))
                    read(unit,iostat=status) rule%others
                    if (status/=0) return
                    if (any(rule%others<1.or.rule%others>n)) return
                end if
            end associate
        end do
        do i=1,n
            call decode_rule(model,i,unit,arity(i),error)
            if (len(error)/=0) return
        end do
        error=''
    end subroutine

    subroutine decode_rule(model,id,unit,n,error)
        type(parametric_model), intent(inout) :: model
        integer, intent(in) :: id,unit,n
        character(:), allocatable, intent(out) :: error
        type(argument), allocatable :: formulas(:)
        integer :: i,status,flags,count
        type(sketch_constraint) :: entry
        character(:), allocatable :: detail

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
                allocate(rule%frame)
                read(unit,iostat=status) rule%frame%origin,rule%frame%axes
                if (status/=0) return
                if (.not.rule%frame%valid()) return
            end if
            if (rule%op==point) then
                read(unit,iostat=status) rule%parameters
                if (status/=0) return
            end if
            if (rule%op==sketch) then
                read(unit,iostat=status) flags,count
                if (status/=0) return
                if (flags<0.or.flags>3.or.count<1) return
                inquire(iolength=i) entry
                if (.not.fits_stream(unit,int(i,int64)*count)) return
                allocate(rule%layout)
                rule%layout%closed=btest(flags,0)
                rule%layout%ndim=2+flags/2
                if (rule%selector>n/rule%layout%ndim) return
                allocate(rule%layout%rules(count))
                read(unit,iostat=status) rule%layout%rules
                if (status/=0) return
                call check_sketch(rule%layout,rule%selector,n-rule%layout%ndim*rule%selector,detail)
                if (len(detail)>0) return
            end if
            if (rule%op==assembly) then
                call read_joins(unit,rule%joins,status)
                if (status/=0) return
            end if
            if (rule%op==pattern) then
                allocate(rule%placement)
                read(unit,iostat=status) rule%placement
                if (status/=0) return
            end if
            if (rule%frame_id/=0) then
                if (model%nodes(rule%frame_id)%rule%op/=work_frame) return
            end if
            if (allocated(rule%others)) then
                do i=1,size(rule%others)
                    if (model%nodes(rule%others(i))%rule%op==scalar) return
                end do
            end if
            if (.not.fits_stream(unit,int(n,int64)*(storage_size(n)/8))) return
            allocate(formulas(n))
            do i=1,n
                call read_text(unit,formulas(i)%text,status,formulas(i)%number)
                if (status/=0) return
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
        if (op==end_face.and.n/=2.or.op==boundary.and.n>2.or.any(op==[instance,member_patch]).and.n==0) return
        if (any(op==[point,work_frame]).and.n/=0) return
        if (op==sketch_edge.and.n/=1) return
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
