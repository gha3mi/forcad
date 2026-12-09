! Studio drawing coordinates map to exact Core geometry through a rigid frame.
module studio_workplane_frame
    use, intrinsic :: iso_c_binding, only: c_double
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
    use forcad, only: rk,nurbs_surface
    use studio_forcad, only: studio_native_patch,affine_transform_t
    use studio_forcad_evaluation, only: evaluate_patch
    use studio_forcad_patch_data, only: native_knot_axis,describe_patch
    use studio_construction, only: resolve_construction_profile
    use studio_single_patch, only: studio_patch_catalog
    use studio_selection, only: selection_target_t,selection_patch,pick_face
    implicit none(type,external)
    private
    integer,parameter,public :: world_xy=1,world_xz=2,world_yz=3,face_plane=4
    real(c_double),parameter :: xyz(3,3)=reshape([1.0_c_double,0.0_c_double,0.0_c_double, &
        0.0_c_double,1.0_c_double,0.0_c_double,0.0_c_double,0.0_c_double,1.0_c_double],[3,3])
    public :: canvas_frame_t,world_drawing_frame,face_drawing_frame,frame_world_point,frame_native_transform

    type :: canvas_frame_t
        integer :: kind=world_xy
        real(c_double) :: origin(3)=0.0_c_double,basis(3,3)=xyz
        character(32) :: caption='World XY'
        character(1) :: axes(3)=['X','Y','Z']
        type(selection_target_t) :: source=selection_target_t()
    end type canvas_frame_t
contains

    pure function world_drawing_frame(kind) result(frame)
        integer,intent(in) :: kind
        type(canvas_frame_t) :: frame

        select case(kind)
        case(world_xz)
            frame%kind=kind
            frame%basis(:,2)=xyz(:,3)
            frame%basis(:,3)=-xyz(:,2)
            frame%caption='World XZ'
            frame%axes=['X','Z','H']
        case(world_yz)
            frame%kind=kind
            frame%basis=xyz(:,[2,3,1])
            frame%caption='World YZ'
            frame%axes=['Y','Z','X']
        case default
            continue
        end select
    end function world_drawing_frame

    subroutine face_drawing_frame(catalog,target,frame,error)
        type(studio_patch_catalog),intent(in) :: catalog
        type(selection_target_t),intent(in) :: target
        type(canvas_frame_t),intent(out) :: frame
        character(:),allocatable,intent(out) :: error
        type(studio_native_patch) :: boundary
        type(selection_target_t) :: face
        type(native_knot_axis) :: knots(3)
        real(rk) :: bounds(2,3),t(3),x(3),y(3),n(3),expected_normal(3),size_n
        real(rk),allocatable :: value(:),u(:),v(:)
        integer :: degree(3),counts(3)
        logical :: planar

        error='Pick a surface or a volume face to set the drawing plane.'
        if(target%category/=selection_patch.or.target%id<1)return
        face=target
        if(target%rank==2)then
            face%feature=0
            face%item=0
        else if(target%rank==3)then
            if(target%feature/=pick_face.or.target%item<1.or.target%item>6)return
        else
            return
        end if
        call resolve_construction_profile(face,boundary,error,catalog)
        if(len(error)>0)return
        if(.not.allocated(boundary%geometry))then
            error='The selected face no longer exists.'
            return
        end if
        bounds=0.0_rk
        degree=0
        counts=0
        error='This face has no stable local axes at its center. Choose another face or a world plane.'
        if(.not.describe_patch(boundary%geometry,2,degree,counts,knots,bounds))return
        t=0.5_rk*(bounds(1,:)+bounds(2,:))
        value=evaluate_patch(boundary%geometry,t,[0,0,0])
        u=evaluate_patch(boundary%geometry,t,[1,0,0])
        v=evaluate_patch(boundary%geometry,t,[0,1,0])
        if(size(value)/=3.or.size(u)/=3.or.size(v)/=3)return
        if(.not.all(ieee_is_finite([value,u,v])))return
        if(norm2(u)<=tiny(1.0_rk).or.norm2(v)<=tiny(1.0_rk))return
        x=u/norm2(u)
        y=v/norm2(v)
        n=x([2,3,1])*y([3,1,2])-x([3,1,2])*y([2,3,1])
        size_n=norm2(n)
        if(size_n<sqrt(epsilon(1.0_rk)))return
        n=n/size_n
        y=n([2,3,1])*x([3,1,2])-n([3,1,2])*x([2,3,1])
        planar=.false.
        select type(g=>boundary%geometry)
        type is(nurbs_surface)
            call g%plane_normal(expected_normal,planar)
        end select
        frame%kind=face_plane
        frame%origin=real(value,c_double)
        frame%basis=real(reshape([x,y,n],[3,3]),c_double)
        frame%caption='Tangent at face center'
        if(planar)frame%caption='Plane of picked face'
        frame%axes=['U','V','N']
        frame%source=face
        error=''
    end subroutine face_drawing_frame

    pure function frame_world_point(frame,local) result(world)
        type(canvas_frame_t),intent(in) :: frame
        real(c_double),intent(in) :: local(3)
        real(c_double) :: world(3)

        world=frame%origin+matmul(frame%basis,local)
    end function frame_world_point

    pure function frame_native_transform(frame) result(transform)
        type(canvas_frame_t),intent(in) :: frame
        type(affine_transform_t) :: transform

        transform%linear=frame%basis
        transform%offset=frame%origin
    end function frame_native_transform
end module studio_workplane_frame
