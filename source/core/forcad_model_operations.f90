!> Evaluation of individual design features. All construction, placement
!! and editing use the direct Core API. The graph owns links and revisions.
module forcad_model_operations
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
    use forcad_kinds, only: rk
    use fordebug, only: debug, debug_error
    use forcad_model_sketch, only: sketch_layout, sketch_report, solve_sketch
    use forcad_model_assemblies, only: connected_group, connected_mesh
    use forcad_utils, only: coordinate_frame, frame_from_points, axis_rotation, accumulate_measure
    use forcad_nurbs_curve, only: nurbs_curve
    use forcad_nurbs_surface, only: nurbs_surface
    use forcad_nurbs_volume, only: nurbs_volume, nurbs_control_lattice
    use forcad_nurbs_construction, only: geometry_pattern, mirror_copy, pattern_placement, &
        apply_pattern_placement, circular_arc, extrude, revolve, sweep, sweep_follow_checked, &
        fillet_corners_checked, chamfer_corners_checked
    implicit none
    private
    public :: geometry, dimension, control_layout, domain, valid_layout, check_input, build_primitive, construct_profile, &
        transform_shape, edit_shape, resolve_pattern, place_copy

    public :: build_sketch, select_sketch_edge, measure_geometry
    integer, parameter, public :: scalar=1, rectangle=2, circle=3, box=4, extrusion=5, end_face=6
    integer, parameter, public :: work_frame=7, boundary=8, point=9, pattern=10, instance=11
    integer, parameter, public :: location=12, polyline=13, arc=14, cylinder=15, tube=16
    integer, parameter, public :: revolution=17, sweeping=18, lofting=19, filling=20, fillet=21, chamfer=22
    integer, parameter, public :: translation=23, rotation=24, scaling=25, reflection=26, affine=27
    integer, parameter, public :: refinement=28, insertion=29, subdivision=30, extraction=31, section=32
    integer, parameter, public :: control=33, weight=34, deformation=35
    integer, parameter, public :: assembly=36, member_patch=37, meshing=38, sketch=39, sketch_edge=40
    real(rk), parameter :: degrees=180.0_rk/acos(-1.0_rk)
    real(rk), parameter :: zero(3)=0.0_rk

    type :: geometry
        type(coordinate_frame) :: frame
        real(rk) :: lengths(3)=0.0_rk
        real(rk), allocatable :: extra_values(:)
        type(geometry_pattern), allocatable :: placement
        type(nurbs_curve), allocatable :: curve
        type(nurbs_surface), allocatable :: surface
        type(nurbs_volume), allocatable :: volume
        type(connected_group), allocatable :: group
        type(connected_mesh), allocatable :: mesh
        type(sketch_report), allocatable :: report
    end type

contains

    ! Validate both API and checkpoint input before any operand is indexed.
    logical function valid_layout(op,n,others,selector) result(ok)
        integer, intent(in) :: op,n,others,selector
        ok=.false.
        if (others<0.or.n<0) return
        if (others>0.and..not.any(op==[sweeping,lofting,filling,assembly,member_patch,control,weight])) return
        if (any(op==[control,weight]).and.others>1) return
        select case(op)
        case(extrusion)
            ok=n==1.or.n==4
        case(scalar,circle,weight,fillet)
            ok=n==1
        case(rectangle,cylinder,refinement,insertion,extraction)
            ok=n==2
        case(box,location,arc,tube,translation,control)
            ok=n==3
        case(end_face,work_frame,boundary,point,instance)
            ok=n==0
        case(pattern)
            ok=n==0.or.n==8
        case(sketch)
            ok=selector>=2.and.selector<=n/2
        case(sketch_edge)
            ok=n==0.and.selector>0
        case(polyline)
            ok=n>=6.and.modulo(n,3)==0
        case(revolution,rotation)
            ok=n==7
        case(sweeping)
            ok=others==1.and.(n==0.or.n==1)
        case(lofting)
            ok=others>=1.and.n==1
        case(filling)
            ok=(others==3.or.others==5).and.n==0
        case(chamfer)
            ok=n==2
        case(scaling,reflection)
            ok=n==6
        case(affine)
            ok=n==15
        case(subdivision,section)
            ok=n==1
        case(assembly)
            ok=n==0.and.others>=1
        case(member_patch)
            ok=n==0.and.others==1
        case(meshing)
            ok=(selector==0.and.n>=1.and.n<=3).or.(selector==1.and.n==1)
        case(deformation)
            ok=(n==7.or.n==8)
        case default
            return
        end select
        if (any(op==[weight,fillet,chamfer,control,deformation])) ok=ok.and.selector>0
        if (any(op==[insertion,refinement,section,extraction])) ok=ok.and.selector>=1.and.selector<=3
        if (op==subdivision) ok=ok.and.any(selector==[-3,-2,-1,1,2,3])
        if (op==point) ok=ok.and.selector>=1.and.selector<=3
    end function

    ! Bare numbers use model lengths, radians or dimensionless values as
    ! appropriate. Explicit quantities must have the expected dimension.
    subroutine check_input(op,i,value,powers,error,selector,angular)
        integer, intent(in) :: op,i,powers(2),selector
        logical, intent(in) :: angular
        real(rk), intent(in) :: value
        character(:), allocatable, intent(inout) :: error
        integer, parameter :: distance=1,positive=2,angle=3,number=4,count=5,nonnegative=6,ratio=7
        integer :: kind
        kind=distance
        select case(op)
        case(rectangle,circle,box,cylinder,tube,sweeping,fillet,chamfer)
            kind=positive
        case(sketch)
            if (angular) kind=angle
        case(extrusion)
            if (i>1) kind=number
        case(arc)
            kind=merge(positive,angle,i==1)
        case(rotation,revolution)
            if (i<=3) kind=number
            if (i==4) kind=angle
        case(reflection)
            if (i<=3) kind=number
        case(scaling)
            if (i<=3) kind=ratio
        case(affine)
            if (i<=9) kind=number
        case(pattern)
            if (i==1) kind=count
            if (i==5) kind=angle
        case(meshing)
            kind=merge(positive,count,selector==1)
        case(lofting)
            kind=count
        case(refinement)
            kind=merge(count,nonnegative,i==1)
        case(insertion)
            kind=merge(number,count,i==1)
        case(extraction,section,subdivision)
            kind=number
        case(weight)
            kind=ratio
        case(deformation)
            if (i<=3) kind=count
            if (i==4) kind=nonnegative
            if (i==8) kind=ratio
        case default
            kind=distance
        end select
        if (any(powers/=0)) then
            select case(kind)
            case(distance,positive)
                if (any(powers/=[1,0])) error='Expected a length in model units.'
            case(angle)
                if (any(powers/=[0,1])) error='Expected an angle in radians or degrees.'
            case default
                error='Expected a dimensionless input.'
            end select
        end if
        if (kind==positive.or.kind==ratio) then
            if (value<=0) error='Expected a positive value.'
        else if (kind==count.or.kind==nonnegative) then
            if (value<merge(1,0,kind==count).or.value/=aint(value).or.value>=real(huge(1),rk)+1.0_rk) then
                error='Expected an integer in the supported range.'
            end if
        end if
        if (op==extrusion.and.i==1.and.value==0) error='Use a nonzero signed extrusion distance.'
    end subroutine

    integer function dimension(body) result(n)
        type(geometry), intent(in) :: body
        n=0
        if (allocated(body%curve)) n=1
        if (allocated(body%surface)) n=2
        if (allocated(body%volume)) n=3
    end function

    !> Integrate the current geometry, including any connected control
    !! corrections. A group owns its corrected patches, so summing the
    !! original inputs would give a different result after an assembly edit.
    !! The optional diagnostic retains the original cause for design responses.
    subroutine measure_geometry(body,ngauss,value,error,diagnostic)
        type(geometry), intent(inout) :: body
        integer, intent(in) :: ngauss
        real(rk), intent(out) :: value
        character(:), allocatable, intent(out) :: error
        type(debug), optional, intent(out) :: diagnostic
        type(debug) :: err
        type(geometry) :: member
        real(rk) :: part
        integer :: i

        if (allocated(body%group)) then
            value=0
            associate(g=>body%group)
                do i=1,size(g%members)
                    if (allocated(g%curves)) member%curve=g%curves%get_patch(i)
                    if (allocated(g%surfaces)) member%surface=g%surfaces%get_patch(i)
                    if (allocated(g%volumes)) member%volume=g%volumes%get_patch(i)
                    call integrate(member,part)
                    call accumulate_measure(value,part,err)
                    if (err%has_error()) exit
                end do
            end associate
        else
            call integrate(body,value)
        end if
        if (present(diagnostic)) diagnostic=err
        if (err%has_error()) then
            error=trim(err%get_message())
        else
            error=''
        end if
    contains
        subroutine integrate(patch,total)
            type(geometry), intent(inout) :: patch
            real(rk), intent(out) :: total

            if (allocated(patch%curve)) then
                call patch%curve%cmp_length(total,merge(ngauss,patch%curve%get_degree()+1,ngauss>0),err=err)
            else if (allocated(patch%surface)) then
                call patch%surface%cmp_area(total,merge(ngauss,patch%surface%get_degree()+1,ngauss>0),err=err)
            else if (allocated(patch%volume)) then
                call patch%volume%cmp_volume(total,merge(ngauss,patch%volume%get_degree()+1,ngauss>0),err=err)
            else
                total=0
                call err%set(code=1303,category='analysis',location='measure_geometry', &
                    message='The target has no measurable geometry.', &
                    suggestion='Choose a curve, surface, volume or assembly.',severity=debug_error)
            end if
        end subroutine
    end subroutine

    ! An ordinal control reference is meaningful only on the same layout.
    function control_layout(body) result(layout)
        type(geometry), intent(in) :: body
        integer :: layout(6)

        layout=0
        if (allocated(body%curve)) layout(1:2)=[body%curve%get_nc(),body%curve%get_degree()]
        if (allocated(body%surface)) layout(1:4)=[body%surface%get_nc(),body%surface%get_degree()]
        if (allocated(body%volume)) layout=[body%volume%get_nc(),body%volume%get_degree()]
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


    subroutine build_sketch(layout,n,x,output,error)
        type(sketch_layout), intent(in) :: layout
        integer, intent(in) :: n
        real(rk), intent(in) :: x(:)
        type(geometry), intent(inout) :: output
        character(:), allocatable, intent(out) :: error
        real(rk), allocatable :: xyz(:)
        allocate(output%report)
        call solve_sketch(layout,n,x,xyz,output%report,error)
        if (len(error)==0) call build_primitive(polyline,xyz,output,error)
    end subroutine

    subroutine select_sketch_edge(source,index,output,error)
        type(geometry), intent(in) :: source
        integer, intent(in) :: index
        type(geometry), intent(inout) :: output
        character(:), allocatable, intent(out) :: error
        real(rk) :: ends(2,3)

        error='Choose a segment of a sketch.'
        if (.not.allocated(source%report)) return
        if (index<1.or.index>=source%curve%get_nc()) return
        ends(1,:)=source%curve%get_Xc(index)
        ends(2,:)=source%curve%get_Xc(index+1)
        allocate(output%curve)
        call output%curve%set(degree=1,nc=2,Xc=ends)
        error=''
    end subroutine

    subroutine build_primitive(op,x,output,error)
        integer, intent(in) :: op
        real(rk), contiguous, intent(in) :: x(:)
        type(geometry), intent(inout) :: output
        character(:), allocatable, intent(inout) :: error
        type(nurbs_curve) :: profile
        real(rk), allocatable :: xyz(:,:)
        integer :: i,n

        associate(frame=>output%frame)
            select case(op)
            case(location)
                frame%origin=frame%point_to_world(x)
                if (.not.all(ieee_is_finite(frame%origin))) error='The point is outside the coordinate range.'
            case(polyline)
                n=size(x)/3
                allocate(output%curve,xyz(n,3))
                do i=1,n
                    xyz(i,:)=frame%point_to_world(x(3*i-2:3*i))
                    if (i==1) cycle
                    if (all(xyz(i,:)==xyz(i-1,:))) then
                        error='Adjacent vertices must be different.'
                        return
                    end if
                end do
                call output%curve%set(degree=1,nc=n,Xc=xyz)
            case(arc)
                allocate(output%curve)
                call circular_arc(frame,x(1),x(2),x(3),output%curve,error)
            case(rectangle)
                allocate(output%surface)
                call output%surface%set_tetragon(x,[2,2],frame=frame)
            case(circle)
                allocate(output%curve)
                call output%curve%set_circle(zero,x(1),frame=frame)
            case(box)
                allocate(output%volume)
                call output%volume%set_hexahedron(x,[2,2,2],frame=frame)
            case(cylinder)
                call profile%set_circle(zero,x(1),frame=frame)
                output%surface=extrude(profile,x(2)*frame%axes(:,3))
            case(tube)
                if (x(2)<=x(1)) then
                    error='Outer radius must exceed inner radius.'
                    return
                end if
                allocate(output%volume)
                call output%volume%set_ring(zero,x(1),x(2),x(3),frame=frame)
            case default
                error='Unsupported primitive.'
            end select
        end associate
    end subroutine

    subroutine construct_profile(op,selector,x,source,frame,output,error,path)
        integer, intent(in) :: op,selector
        real(rk), contiguous, intent(in) :: x(:)
        type(geometry), intent(in) :: source
        type(coordinate_frame), intent(in) :: frame
        type(geometry), intent(inout) :: output
        character(:), allocatable, intent(inout) :: error
        type(geometry), optional, intent(in) :: path
        real(rk) :: axis(3),pivot(3)

        if (dimension(source)<1.or.dimension(source)>2) then
            error='Choose a curve or surface profile.'
            return
        end if
        select case(op)
        case(revolution)
            axis=frame%vector_to_world(x(:3))
            pivot=frame%point_to_world(x(5:7))
            if (all(axis==0).or.x(4)==0.or.abs(x(4))>2*acos(-1.0_rk)) then
                error='Use a nonzero axis and a signed angle of at most one turn.'
                return
            end if
            if (allocated(source%curve)) then
                output%surface=revolve(source%curve,pivot,axis,x(4))
            else
                output%volume=revolve(source%surface,pivot,axis,x(4))
            end if
        case(sweeping)
            if (.not.allocated(path%curve)) then
                error='The sweep path must be a curve.'
                return
            end if
            if (allocated(source%curve)) then
                if (size(x)==0) then
                    output%surface=sweep(source%curve,path%curve,frame%origin)
                else
                    allocate(output%surface)
                    call sweep_follow_checked(source%curve,path%curve,x(1),origin=frame%origin,surface=output%surface,detail=error)
                end if
            else
                if (size(x)==0) then
                    output%volume=sweep(source%surface,path%curve,frame%origin)
                else
                    allocate(output%volume)
                    call sweep_follow_checked(source%surface,path%curve,x(1),origin=frame%origin,volume=output%volume,detail=error)
                end if
            end if
        case(fillet,chamfer)
            if (.not.allocated(source%curve)) then
                error='Choose a curve with an eligible corner.'
                return
            end if
            allocate(output%curve)
            if (op==fillet) then
                call fillet_corners_checked(source%curve,[selector],x(1),output%curve,error)
            else
                call chamfer_corners_checked(source%curve,[selector],x(1),output%curve,error,x(2))
            end if
        case default
            error='Unsupported profile operation.'
        end select
    end subroutine

    ! Resolve expression inputs once per changed pattern, independently of
    ! the number of named instances. The direct API stores angles in degrees.
    subroutine resolve_pattern(base,x,frame,output,error)
        type(geometry_pattern), intent(in) :: base
        real(rk), contiguous, intent(in) :: x(:)
        type(coordinate_frame), intent(in) :: frame
        type(geometry), intent(inout) :: output
        character(:), allocatable, intent(out) :: error
        real(rk) :: linear(3,3),offset(3),pivot(3)

        output%placement=base
        associate(p=>output%placement)
            if (size(x)>0) then
                p%copies=int(x(1))
                p%direction=x(2:4)
                p%angle=x(5)*degrees
                p%origin=x(6:8)
            end if
            p%origin=frame%point_to_world(p%origin)
            p%direction=frame%vector_to_world(p%direction)
            call pattern_placement(p,p%copies,linear,offset,pivot,error)
        end associate
    end subroutine

    subroutine copy_shape(source,output)
        type(geometry), intent(in) :: source
        type(geometry), intent(inout) :: output
        if (allocated(source%curve)) output%curve=source%curve
        if (allocated(source%surface)) output%surface=source%surface
        if (allocated(source%volume)) output%volume=source%volume
    end subroutine

    subroutine place_copy(source,placement,index,output,error)
        type(geometry), intent(in) :: source
        type(geometry_pattern), intent(in) :: placement
        integer, intent(in) :: index
        type(geometry), intent(inout) :: output
        character(:), allocatable, intent(out) :: error
        real(rk) :: linear(3,3),offset(3),pivot(3)
        call pattern_placement(placement,index,linear,offset,pivot,error)
        if (len(error)/=0) return
        call copy_shape(source,output)
        if (allocated(output%curve)) call apply_pattern_placement(output%curve,placement,index,error)
        if (allocated(output%surface)) call apply_pattern_placement(output%surface,placement,index,error)
        if (allocated(output%volume)) call apply_pattern_placement(output%volume,placement,index,error)
        associate(frame=>output%frame)
            frame%origin=matmul(linear,frame%origin-pivot)+pivot+offset
            frame%axes=matmul(linear,frame%axes)
            if (placement%mode==mirror_copy) frame%axes(:,2)=-frame%axes(:,2)
            if (.not.frame%valid()) error='The placed frame is invalid.'
        end associate
    end subroutine

    subroutine transform_shape(op,x,source,frame,output,error)
        integer, intent(in) :: op
        real(rk), contiguous, intent(in) :: x(:)
        type(geometry), intent(in) :: source
        type(coordinate_frame), intent(in) :: frame
        type(geometry), intent(inout) :: output
        character(:), allocatable, intent(inout) :: error
        real(rk) :: linear(3,3),offset(3),pivot(3),origin(3),axes(3,3)
        logical :: ok
        integer :: i

        if (dimension(source)==0) then
            error='Choose a curve, surface or volume to transform.'
            return
        end if
        linear=reshape([1,0,0,0,1,0,0,0,1],[3,3])
        offset=0
        pivot=0
        select case(op)
        case(translation)
            offset=x
        case(rotation)
            call axis_rotation(x(:3),mod(x(4),2*acos(-1.0_rk))*degrees,linear,ok)
            if (.not.ok) then
                error='Choose a nonzero rotation axis.'
                return
            end if
            pivot=x(5:7)
        case(scaling)
            do i=1,3
                linear(i,i)=x(i)
            end do
            pivot=x(4:6)
        case(reflection)
            call place_copy(source,geometry_pattern(mode=mirror_copy,direction=frame%vector_to_world(x(:3)), &
                origin=frame%point_to_world(x(4:6))),1,output,error)
            return
        case(affine)
            linear=reshape(x(:9),[3,3])
            offset=x(10:12)
            pivot=x(13:15)
        case default
            error='Unsupported transformation.'
            return
        end select
        call frame%resolve_affine(linear,offset,pivot)
        axes=matmul(linear,source%frame%axes)
        origin=matmul(linear,source%frame%origin-pivot)+pivot+offset
        call frame_from_points(zero,axes(:,1),axes(:,2),output%frame,ok)
        output%frame%origin=origin
        if (.not.ok.or.dot_product(axes(:,3),output%frame%axes(:,3))<=0) then
            error='Choose an invertible, orientation-preserving transform or use mirror.'
            return
        end if
        call copy_shape(source,output)
        if (allocated(output%curve)) call output%curve%transform(linear,offset,pivot,spatial=.true.)
        if (allocated(output%surface)) call output%surface%transform(linear,offset,pivot,spatial=.true.)
        if (allocated(output%volume)) call output%volume%transform(linear,offset,pivot,spatial=.true.)
    end subroutine

    ! Ordered edits work on a new named output. The previous node is never
    ! mutated. Restrict evaluates just the requested half of a split.
    subroutine edit_shape(op,selector,x,source,frame,output,error)
        integer, intent(in) :: op,selector
        real(rk), contiguous, intent(in) :: x(:)
        type(geometry), intent(in) :: source
        type(coordinate_frame), intent(in) :: frame
        type(geometry), intent(inout) :: output
        character(:), allocatable, intent(inout) :: error
        real(rk) :: lo,hi,a,b
        logical :: wrapped
        integer :: axis,n

        n=dimension(source)
        if (n==0) then
            error='Choose a curve, surface or volume to edit.'
            return
        end if
        if (op==control.or.op==weight.or.op==deformation) then
            call edit_controls(op,selector,x,source,frame,output,error)
            return
        end if
        axis=abs(selector)
        if (axis<1.or.axis>n) then
            error='This patch does not have the requested parameter direction.'
            return
        end if
        if (op==refinement) then
            call refine_shape(source,axis,int(x(1)),int(x(2)),output,error)
            return
        end if
        if (x(1)<0.or.x(1)>1) then
            error='The normalized position must lie in [0,1].'
            return
        end if
        call domain(source,axis,lo,hi,wrapped)
        a=(1-x(1))*lo+x(1)*hi
        select case(op)
        case(section)
            select case(n)
            case(2)
                output%curve=source%surface%slice(axis,a)
            case(3)
                output%surface=source%volume%slice(axis,a)
            case default
                error='Choose a surface or volume for a section.'
            end select
        case(insertion)
            if (a<=lo.or.a>=hi) then
                error='Insert an interior knot.'
                return
            end if
            call copy_shape(source,output)
            call insert(output,axis,[a],[int(x(2))])
        case(extraction,subdivision)
            if (op==extraction) then
                if (x(2)>1.or.x(2)<=x(1)) then
                    error='Choose increasing bounds in [0,1].'
                    return
                end if
                b=(1-x(2))*lo+x(2)*hi
            else
                if (a<=lo.or.a>=hi) then
                    error='Split at an interior position.'
                    return
                end if
                b=merge(a,hi,selector<0)
                if (selector<0) a=lo
            end if
            if (n==1) output%curve=source%curve%restrict(a,b)
            if (n==2) output%surface=source%surface%restrict(axis,a,b)
            if (n==3) output%volume=source%volume%restrict(axis,a,b)
        case default
            error='Unsupported patch edit.'
        end select
    end subroutine

    subroutine insert(body,axis,knots,multiplicity)
        type(geometry), intent(inout) :: body
        integer, intent(in) :: axis
        integer, contiguous, intent(in) :: multiplicity(:)
        real(rk), contiguous, intent(in) :: knots(:)
        if (allocated(body%curve)) call body%curve%insert_knots(knots,multiplicity)
        if (allocated(body%surface)) call body%surface%insert_knots(axis,knots,multiplicity)
        if (allocated(body%volume)) call body%volume%insert_knots(axis,knots,multiplicity)
    end subroutine

    ! Count nonempty spans once. Insert all subdivisions in one Core call.
    subroutine refine_shape(source,axis,parts,increase,output,error)
        type(geometry), intent(in) :: source
        integer, intent(in) :: axis,parts,increase
        type(geometry), intent(inout) :: output
        character(:), allocatable, intent(inout) :: error
        real(rk), allocatable :: knots(:),values(:)
        integer, allocatable :: multiplicity(:)
        integer :: p,n,i,j,m,spans
        real(rk) :: t

        if (allocated(source%curve)) then
            p=source%curve%get_degree()
            n=source%curve%get_nc()
            knots=source%curve%get_knot()
        else if (allocated(source%surface)) then
            p=source%surface%get_degree(axis)
            n=source%surface%get_nc(axis)
            knots=source%surface%get_knot(axis)
        else
            p=source%volume%get_degree(axis)
            n=source%volume%get_nc(axis)
            knots=source%volume%get_knot(axis)
        end if
        spans=count(knots(p+2:n+1)>knots(p+1:n))
        if (spans<1.or.increase>(huge(p)-size(knots))/(spans+1)) then
            error='The requested degree elevation is not representable.'
            return
        end if
        if (parts-1>(huge(n)-size(knots)-increase*(spans+1))/spans) then
            error='The requested refinement is not representable.'
            return
        end if
        call copy_shape(source,output)
        if (increase>0) then
            if (allocated(output%curve)) call output%curve%elevate_degree(increase)
            if (allocated(output%surface)) call output%surface%elevate_degree(axis,increase)
            if (allocated(output%volume)) call output%volume%elevate_degree(axis,increase)
        end if
        if (parts==1) return
        m=spans*(parts-1)
        allocate(values(m),multiplicity(m))
        multiplicity=1
        m=0
        do i=p+1,n
            if (knots(i+1)<=knots(i)) cycle
            do j=1,parts-1
                t=real(j,rk)/parts
                m=m+1
                values(m)=(1-t)*knots(i)+t*knots(i+1)
            end do
        end do
        call insert(output,axis,values,multiplicity)
    end subroutine

    subroutine edit_controls(op,index,x,source,frame,output,error)
        integer, intent(in) :: op,index
        real(rk), contiguous, intent(in) :: x(:)
        type(geometry), intent(in) :: source
        type(coordinate_frame), intent(in) :: frame
        type(geometry), intent(inout) :: output
        character(:), allocatable, intent(inout) :: error
        type(nurbs_control_lattice) :: lattice
        real(rk), allocatable :: xyz(:,:),moved(:,:),position(:)
        integer :: i

        if (op==deformation) then
            if (x(4)>3) then
                error='Choose a single handle or a U, V or W row.'
                return
            end if
            if (allocated(source%curve)) xyz=source%curve%get_Xc()
            if (allocated(source%surface)) xyz=source%surface%get_Xc()
            if (allocated(source%volume)) xyz=source%volume%get_Xc()
            call lattice%fit(xyz,error,nc=int(x(:3)),frame=frame,spatial=.true.)
            if (len(error)/=0) return
            if (size(x)==8) then
                call lattice%edit_handle(index,error,row=int(x(4)),offset=x(5:7),weight=x(8),frame=frame)
            else
                call lattice%edit_handle(index,error,row=int(x(4)),offset=x(5:7),frame=frame)
            end if
            if (len(error)/=0) return
            call lattice%evaluate(moved,error)
            if (len(error)/=0) return
            call copy_shape(source,output)
            if (allocated(output%curve)) call output%curve%modify_Xc(moved,spatial=.true.)
            if (allocated(output%surface)) call output%surface%modify_Xc(moved,spatial=.true.)
            if (allocated(output%volume)) call output%volume%modify_Xc(moved,spatial=.true.)
            return
        end if
        if (allocated(source%curve)) position=source%curve%get_Xc(index)
        if (allocated(source%surface)) position=source%surface%get_Xc(index)
        if (allocated(source%volume)) position=source%volume%get_Xc(index)
        if (size(position)/=3) then
            error='The selected control point is unavailable.'
            return
        end if
        call copy_shape(source,output)
        if (op==weight) then
            if (allocated(output%curve)) call output%curve%modify_Wc(x(1),index)
            if (allocated(output%surface)) call output%surface%modify_Wc(x(1),index)
            if (allocated(output%volume)) call output%volume%modify_Wc(x(1),index)
        else
            position=position+frame%vector_to_world(x)
            do i=1,3
                if (allocated(output%curve)) call output%curve%modify_Xc(position(i),index,i)
                if (allocated(output%surface)) call output%surface%modify_Xc(position(i),index,i)
                if (allocated(output%volume)) call output%volume%modify_Xc(position(i),index,i)
            end do
        end if
    end subroutine
end module forcad_model_operations
