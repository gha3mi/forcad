module studio_forcad_primitives
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
    use forcad, only: rk, nurbs_curve, nurbs_surface, nurbs_volume, revolve, extrude, rotation, axis_rotation, coordinate_frame
    use studio_forcad_transforms, only: studio_native_patch
    implicit none(type, external)
    private

    public :: stage_studio_primitive, primitive_names, primitive_actions
    public :: point_shape, line_shape, circle_shape, arc_shape
    public :: rectangle_shape, box_shape, cylinder_shape, tube_shape

    integer, parameter :: point_shape=1,line_shape=2,circle_shape=3,arc_shape=4
    integer, parameter :: rectangle_shape=5,box_shape=6,cylinder_shape=7,tube_shape=8
    character(len=20), parameter :: primitive_names(8)=[character(len=20):: &
        'Point','Line','Circle','Arc','Rectangle','Box','Cylinder surface','Tube volume']
    character(len=9), parameter :: primitive_actions(8)=[character(len=9):: &
        'point','line','circle','arc','rectangle','box','cylinder','tube']
    real(rk), parameter :: identity(3,3)=reshape([1,0,0,0,1,0,0,0,1],[3,3])
    real(rk), parameter :: origin_at_zero(3)=0.0_rk,positive_z(3)=[0.0_rk,0.0_rk,1.0_rk]
    real(rk), parameter :: radians_per_degree=acos(-1.0_rk)/180.0_rk

contains

    subroutine stage_studio_primitive(primitive,origin,values,object,error,normal,frame)
        integer, intent(in) :: primitive
        real(rk), intent(in) :: origin(3),values(3)
        real(rk), intent(in), optional :: normal(3)
        type(coordinate_frame), intent(in), optional :: frame
        type(studio_native_patch), intent(out) :: object
        character(:), allocatable, intent(out) :: error
        type(nurbs_curve) :: curve,carrier
        type(nurbs_surface) :: surface,revolved
        type(nurbs_volume) :: volume
        real(rk) :: radial(3),base(3),matrix(3,3),unit(3),axis(3)
        logical :: valid,place

        error='Choose a supported primitive type.'
        if(primitive<1.or.primitive>size(primitive_names))return
        error='Enter finite coordinates and dimensions.'
        if(.not.all(ieee_is_finite(origin)).or..not.all(ieee_is_finite(values)))return

        place=.false.
        if(present(frame))then
            place=any(frame%axes/=identity).or.any(frame%origin/=0)
            error='Choose a valid right-handed coordinate frame.'
            if(.not.frame%valid())return
        end if
        base=origin
        if(present(normal))then
            error='Plane placement requires a surface, volume, circle or arc.'
            if(primitive==point_shape.or.primitive==line_shape)return
            error='Enter a finite, nonzero plane normal.'
            if(.not.all(ieee_is_finite(normal)).or.all(normal==0.0_rk))return
            unit=normal/maxval(abs(normal))
            axis=[-unit(2),unit(1),0.0_rk]
            if(all(axis==0.0_rk))axis=[1.0_rk,0.0_rk,0.0_rk]
            call axis_rotation(axis,atan2d(norm2(unit(:2)),unit(3)),matrix,valid)
            if(.not.valid)return
            base=0.0_rk
        end if

        select case(primitive)
        case(point_shape)
            call curve%set(knot=[0.0_rk,1.0_rk],Xc=reshape(origin,[1,3]),degree=0)
            allocate(object%geometry,source=curve)
        case(line_shape)
            error='The endpoints must be different.'
            if(all(origin==values))return
            call set_segment(curve,origin,values)
            allocate(object%geometry,source=curve)
        case(circle_shape)
            error='The radius must be greater than zero.'
            if(values(1)<=0.0_rk)return
            call curve%set_circle(base,values(1))
            allocate(object%geometry,source=curve)
        case(arc_shape)
            error='Use a positive radius and a nonzero sweep from −360° to 360°.'
            if(values(1)<=0.0_rk.or.values(3)==0.0_rk.or.abs(values(3))>360.0_rk)return
            ! Reuse the exact ForCAD revolution, then extract the circular
            ! boundary of the cylindrical patch at the start of its carrier.
            radial=[values(1),0.0_rk,0.0_rk]
            call set_segment(carrier,radial,radial+positive_z)
            revolved=revolve(carrier,origin_at_zero,positive_z,values(3)*radians_per_degree)
            curve=revolved%slice(1,0.0_rk)
            call curve%transform(rotation(0.0_rk,0.0_rk,modulo(values(2),360.0_rk)),base)
            allocate(object%geometry,source=curve)
        case(rectangle_shape)
            error='Width and height must be greater than zero.'
            if(any(values(:2)<=0.0_rk))return
            call surface%set_tetragon(values(:2),[2,2])
            call surface%transform(identity,base)
            allocate(object%geometry,source=surface)
        case(box_shape)
            error='Width, depth and height must be greater than zero.'
            if(any(values<=0.0_rk))return
            call volume%set_hexahedron(values,[2,2,2])
            call volume%transform(identity,base)
            allocate(object%geometry,source=volume)
        case(cylinder_shape)
            error='Radius and height must be greater than zero.'
            if(any(values(:2)<=0.0_rk))return
            call curve%set_circle(base,values(1))
            surface=extrude(curve,values(2)*positive_z)
            allocate(object%geometry,source=surface)
        case(tube_shape)
            error='Use a positive inner radius, a larger outer radius and a positive height.'
            if(values(1)<=0.0_rk.or.values(2)<=values(1).or.values(3)<=0.0_rk)return
            call volume%set_ring(base,values(1),values(2),values(3))
            allocate(object%geometry,source=volume)
        case default
            return
        end select
        select type(geometry=>object%geometry)
        type is(nurbs_curve)
            if(present(normal))call geometry%transform(matrix,origin)
            if(place)call geometry%transform(frame%axes,frame%origin)
            valid=geometry%is_valid()
        type is(nurbs_surface)
            if(present(normal))call geometry%transform(matrix,origin)
            if(place)call geometry%transform(frame%axes,frame%origin)
            valid=geometry%is_valid()
        type is(nurbs_volume)
            if(present(normal))call geometry%transform(matrix,origin)
            if(place)call geometry%transform(frame%axes,frame%origin)
            valid=geometry%is_valid()
        class default
            valid=.false.
        end select
        error=''
        if(.not.valid)then
            deallocate(object%geometry)
            error='ForCAD could not create the requested '//trim(primitive_names(primitive))//'.'
        end if
    end subroutine stage_studio_primitive

    subroutine set_segment(curve,first,last)
        type(nurbs_curve), intent(inout) :: curve
        real(rk), intent(in) :: first(3),last(3)
        real(rk) :: controls(2,3)

        controls(1,:)=first
        controls(2,:)=last
        call curve%set(knot=[0.0_rk,0.0_rk,1.0_rk,1.0_rk],Xc=controls,degree=1)
    end subroutine set_segment
end module studio_forcad_primitives
