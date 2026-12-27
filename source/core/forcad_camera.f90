module forcad_camera
    !! World-to-screen projection for native faces, display grids and pointer rays.
    !! Screen Y points down. Depth is in model units and increases toward the eye.
    use, intrinsic :: iso_fortran_env, only: dp=>real64
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
    implicit none(type,external)
    private

    public :: viewport_camera,camera_lens,camera_pose,configure_perspective,field_of_view,focal_length
    public :: project_vertex,project_vertices,project_view,view_position,unproject_vertex,camera_ray,output_ray
    public :: projection_weight,camera_visible,projected_fraction,projected_bounds
    public :: projected_hull,clip_projected_segment,clip_projected_polygon,projected_axes,drag_in_frame
    real(dp),parameter :: degrees=180.0_dp/acos(-1.0_dp)

    type :: viewport_camera
        real(dp) :: center(3)=0,screen(2)=0,radius=1,scale=1
        real(dp) :: basis(3,3)=reshape(real([1,0,0,0,-1,0,0,0,1],dp),[3,3])
        real(dp) :: distance=0 !! Zero selects parallel rays.
        real(dp) :: near=0     !! Distance of the clipping plane from the eye.
    end type

    type(viewport_camera),parameter,public :: default_camera=viewport_camera()

    type :: camera_lens
        logical :: perspective=.false.
        real(dp) :: sensor=36,focal=50  !! Horizontal sensor width and focal length, in mm.
        real(dp) :: target(3)=0,distance=0 !! Zero distance requests automatic framing.
    end type

contains

    pure real(dp) function field_of_view(sensor,focal) result(angle)
        !! Horizontal angle in degrees. Zero indicates an invalid lens.
        real(dp),intent(in) :: sensor,focal
        angle=0
        if(.not.all(ieee_is_finite([sensor,focal])))return
        if(min(sensor,focal)<=0)return
        angle=2*degrees*atan2(sensor*0.5_dp,focal)
    end function

    pure real(dp) function focal_length(sensor,angle) result(focal)
        real(dp),intent(in) :: sensor,angle
        real(dp) :: slope
        focal=0
        if(.not.all(ieee_is_finite([sensor,angle])))return
        if(sensor<=0.or.angle<=0.or.angle>=180)return
        slope=tan(angle/(2*degrees))
        if(slope<=max(tiny(slope),0.5_dp*sensor/huge(sensor)))return
        focal=(0.5_dp*sensor)/slope
    end function

    pure subroutine camera_pose(eye,target,up,basis,distance,valid)
        !! Construct an orthonormal right, down, backward basis. Only the
        !! direction of up matters, so oblique up vectors are accepted.
        real(dp),intent(in) :: eye(3),target(3),up(3)
        real(dp),intent(out) :: basis(3,3),distance
        logical,intent(out) :: valid
        real(dp) :: z(3),x(3),v(3),length

        valid=.false.
        if(.not.all(ieee_is_finite([eye,target,up])))return
        if(any(abs(eye)>huge(1.0_dp)-abs(target).and.(eye<0.neqv.target<0)))return
        z=eye-target
        distance=norm2(z)
        length=maxval(abs(up))
        if(distance<=tiny(distance).or..not.ieee_is_finite(distance).or.length==0)return
        z=z/distance
        v=up/length
        x=[v(2)*z(3)-v(3)*z(2),v(3)*z(1)-v(1)*z(3),v(1)*z(2)-v(2)*z(1)]
        length=norm2(x)
        if(length<=64*epsilon(length))return
        x=x/length
        basis(1,:)=x
        basis(2,:)=[x(2)*z(3)-x(3)*z(2),x(3)*z(1)-x(1)*z(3),x(1)*z(2)-x(2)*z(1)]
        basis(3,:)=z
        valid=.true.
    end subroutine

    pure subroutine configure_perspective(camera,distance,width,sensor,focal,valid,near)
        !! Keep the existing target, basis and principal point. Width is the
        !! active sensor width in pixels, including any digital magnification.
        type(viewport_camera),intent(inout) :: camera
        real(dp),intent(in) :: distance,width,sensor,focal
        logical,intent(out) :: valid
        real(dp),intent(in),optional :: near
        real(dp) :: plane,scale

        valid=.false.
        if(.not.all(ieee_is_finite([distance,width,sensor,focal])))return
        if(min(distance,width,sensor,focal)<=0)return
        plane=distance*1.0e-4_dp
        if(present(near))plane=near
        if(.not.ieee_is_finite(plane))return
        if(plane<tiny(plane).or.plane>=distance.or.distance-plane==distance)return
        scale=width*(focal/sensor)/distance
        if(.not.ieee_is_finite(scale).or.scale<=0)return
        camera%scale=scale
        camera%distance=distance
        camera%near=plane
        valid=.true.
    end subroutine

    pure real(dp) function projection_weight(camera,z) result(w)
        type(viewport_camera),intent(in) :: camera
        real(dp),intent(in) :: z
        w=1
        if(camera%distance>0)w=max(camera%near,camera%distance-z)/camera%distance
    end function

    pure logical function camera_visible(camera,z) result(visible)
        type(viewport_camera),intent(in) :: camera
        real(dp),intent(in) :: z
        visible=camera%distance==0.or.z<=camera%distance-camera%near
    end function

    pure function project_view(camera,view) result(point)
        !! Keep the unclipped depth and use a reversible extension outside
        !! the frustum, so edges can be clipped before coverage and picking.
        type(viewport_camera),intent(in) :: camera
        real(dp),intent(in) :: view(3)
        real(dp) :: point(3)
        point(3)=view(3)
        point(:2)=camera%screen+camera%scale*view(:2)/projection_weight(camera,view(3))
    end function

    pure function view_position(camera,point) result(view)
        type(viewport_camera),intent(in) :: camera
        real(dp),intent(in) :: point(3)
        real(dp) :: view(3)
        view(3)=point(3)
        view(:2)=(point(:2)-camera%screen)*projection_weight(camera,point(3))/camera%scale
    end function

    pure function project_vertex(camera,xyz) result(projected)
        type(viewport_camera),intent(in) :: camera
        real(dp),intent(in) :: xyz(3)
        real(dp) :: projected(3)
        projected=project_view(camera,matmul(camera%basis,xyz-camera%center))
    end function

    pure subroutine project_vertices(camera,points,projected)
        type(viewport_camera),intent(in) :: camera
        real(dp),intent(in) :: points(:,:)
        real(dp),intent(out) :: projected(3,size(points,2))
        real(dp) :: view(3)
        integer :: i

        if(camera%distance==0)then
            do i=1,size(points,2)
                view=matmul(camera%basis,points(:3,i)-camera%center)
                projected(:,i)=[camera%screen+camera%scale*view(:2),view(3)]
            end do
        else
            do i=1,size(points,2)
                projected(:,i)=project_vertex(camera,points(:3,i))
            end do
        end if
    end subroutine

    pure function unproject_vertex(camera,point) result(xyz)
        type(viewport_camera),intent(in) :: camera
        real(dp),intent(in) :: point(3)
        real(dp) :: xyz(3)
        xyz=camera%center+matmul(transpose(camera%basis),view_position(camera,point))
    end function

    pure subroutine camera_ray(camera,xy,origin,direction)
        !! Origin is on the target plane. A unit change in the ray parameter
        !! increases camera depth by one model unit, in both projections.
        type(viewport_camera),intent(in) :: camera
        real(dp),intent(in) :: xy(2)
        real(dp),intent(out) :: origin(3),direction(3)
        real(dp) :: offset(3)
        offset=matmul(transpose(camera%basis(:2,:)),(xy-camera%screen)/camera%scale)
        origin=camera%center+offset
        direction=camera%basis(3,:)
        if(camera%distance>0)direction=direction-offset/camera%distance
    end subroutine

    pure subroutine output_ray(camera,xy,front,lens,focus,origin,ray)
        !! lens is a physical offset on the aperture. Keep pointer rays pinhole.
        type(viewport_camera),intent(in) :: camera
        real(dp),intent(in) :: xy(2),front,lens(2),focus
        real(dp),intent(out) :: origin(3),ray(3)
        real(dp) :: shift(3)

        call camera_ray(camera,xy,origin,ray)
        if(camera%distance>0)then
            shift=matmul(transpose(camera%basis(:2,:)),lens)
            ray=ray+shift/merge(focus,camera%distance,focus>0)
            origin=camera%center+camera%distance*camera%basis(3,:)+shift-camera%near*ray
        else
            origin=origin+front*ray
        end if
        ray=-ray/norm2(ray)
    end subroutine

    pure real(dp) function projected_fraction(camera,za,zb,t) result(fraction)
        !! Recover the model parameter from a fraction along a visible screen segment.
        type(viewport_camera),intent(in) :: camera
        real(dp),intent(in) :: za,zb,t
        real(dp) :: a,b
        fraction=t
        if(camera%distance==0)return
        a=t*projection_weight(camera,za)
        b=(1-t)*projection_weight(camera,zb)
        if(a+b>0)fraction=a/(a+b)
    end function

    pure subroutine clip_projected_segment(camera,a,b,visible,fractions)
        type(viewport_camera),intent(in) :: camera
        real(dp),intent(inout) :: a(3),b(3)
        logical,intent(out) :: visible
        real(dp),optional,intent(out) :: fractions(2)
        real(dp) :: plane,t,p(3),q(3)
        logical :: first,last

        if(present(fractions))fractions=[0,1]
        first=camera_visible(camera,a(3))
        last=camera_visible(camera,b(3))
        visible=first.or.last
        if(first.eqv.last)return
        plane=camera%distance-camera%near
        t=(plane-a(3))/(b(3)-a(3))
        p=view_position(camera,a)
        q=view_position(camera,b)
        p=project_view(camera,[(1-t)*p(:2)+t*q(:2),plane])
        if(first)then
            b=p
            if(present(fractions))fractions(2)=t
        else
            a=p
            if(present(fractions))fractions(1)=t
        end if
    end subroutine

    pure subroutine clip_projected_polygon(camera,points,polygon,n)
        type(viewport_camera),intent(in) :: camera
        real(dp),intent(in) :: points(:,:)
        real(dp),intent(out) :: polygon(:,:)
        integer,intent(out) :: n
        integer :: i,j
        logical :: first,last,visible
        real(dp) :: a(3),b(3)

        n=0
        j=size(points,2)
        if(j==0)return
        first=camera_visible(camera,points(3,j))
        do i=1,size(points,2)
            last=camera_visible(camera,points(3,i))
            if(first.neqv.last)then
                a=points(:3,j)
                b=points(:3,i)
                call clip_projected_segment(camera,a,b,visible)
                if(n>=size(polygon,2))then
                    n=0
                    return
                end if
                n=n+1
                polygon(:3,n)=merge(b,a,first)
            end if
            if(last)then
                if(n>=size(polygon,2))then
                    n=0
                    return
                end if
                n=n+1
                polygon(:3,n)=points(:3,i)
            end if
            j=i
            first=last
        end do
    end subroutine

    pure subroutine projected_hull(camera,points,hull,n)
        !! Candidates for the projected convex hull of a near-clipped quad or box.
        !! Include diagonal intersections to enclose warped bilinear faces.
        !! With k visible corners out of m, allow k*(1+m-k) columns (6 for a quad, 20 for a box).
        type(viewport_camera),intent(in) :: camera
        real(dp),intent(in) :: points(:,:)
        real(dp),intent(out) :: hull(:,:)
        integer,intent(out) :: n
        integer :: i,j
        real(dp) :: a(3),b(3)
        logical :: visible

        n=0
        if(size(points,1)<3.or.size(hull,1)<2)return
        do i=1,size(points,2)
            if(.not.camera_visible(camera,points(3,i)))cycle
            if(n>=size(hull,2))then
                n=0
                return
            end if
            a=points(:3,i)
            n=n+1
            hull(:2,n)=a(:2)
            do j=1,size(points,2)
                if(camera_visible(camera,points(3,j)))cycle
                b=points(:3,j)
                call clip_projected_segment(camera,a,b,visible)
                if(n>=size(hull,2))then
                    n=0
                    return
                end if
                n=n+1
                hull(:2,n)=b(:2)
            end do
        end do
    end subroutine

    pure function projected_bounds(camera,points) result(bounds)
        type(viewport_camera),intent(in) :: camera
        real(dp),intent(in) :: points(:,:)
        real(dp) :: bounds(4),hull(2,20),delta(2),far,lo(2),hi(2),margin(2)
        integer :: i,n

        bounds=[huge(1.0_dp),huge(1.0_dp),-huge(1.0_dp),-huge(1.0_dp)]
        if(size(points,2)==0)return
        if(camera%distance>0)then
            if(.not.camera_visible(camera,minval(points(3,:))))return
            if(.not.camera_visible(camera,maxval(points(3,:))))then
                if(size(points,2)<=8)then
                    call projected_hull(camera,points,hull,n)
                    bounds(:2)=minval(hull(:,:n),dim=2)
                    bounds(3:)=maxval(hull(:,:n),dim=2)
                else
                    ! Bound a whole grid in linear time. Undo perspective,
                    ! then bound each signed offset at both ends of the visible
                    ! depth interval. Crossing the near plane does not imply
                    ! that the grid reaches the screen center.
                    far=projection_weight(camera,minval(points(3,:)))
                    lo=huge(1.0_dp)
                    hi=-huge(1.0_dp)
                    do i=1,size(points,2)
                        delta=(points(:2,i)-camera%screen)*projection_weight(camera,points(3,i))
                        lo=min(lo,delta)
                        hi=max(hi,delta)
                    end do
                    bounds(:2)=camera%screen+lo/merge(camera%near/camera%distance,far,lo<0)
                    bounds(3:)=camera%screen+hi/merge(camera%near/camera%distance,far,hi>0)
                end if
                margin=64*epsilon(1.0_dp)*max(1.0_dp,abs(camera%screen),abs(bounds(:2)),abs(bounds(3:)))
                bounds(:2)=bounds(:2)-margin
                bounds(3:)=bounds(3:)+margin
                return
            end if
        end if
        bounds(:2)=minval(points(:2,:),dim=2)
        bounds(3:)=maxval(points(:2,:),dim=2)
    end function

    pure function projected_axes(camera,axes,origin) result(tangent)
        !! Screen directions in units of local magnification at the pivot.
        type(viewport_camera),intent(in) :: camera
        real(dp),intent(in) :: axes(3,3),origin(3)
        real(dp) :: tangent(2,3),view(3),local(3,3)
        integer :: i
        local=matmul(camera%basis,axes)
        tangent=local(:2,:)
        if(camera%distance==0)return
        view=matmul(camera%basis,origin-camera%center)
        if(.not.camera_visible(camera,view(3)))then
            tangent=0
            return
        end if
        do i=1,3
            tangent(:,i)=tangent(:,i)+view(:2)*(local(3,i)/(camera%distance-view(3)))
        end do
    end function

    pure subroutine drag_in_frame(camera,axes,origin,delta,axis,minimum,offset,visible)
        !! Invert an axis, local XY or screen-plane drag at a fixed world pivot.
        type(viewport_camera),intent(in) :: camera
        real(dp),intent(in) :: axes(3,3),origin(3),delta(2),minimum
        integer,intent(in) :: axis
        real(dp),intent(out) :: offset(3)
        logical,intent(out) :: visible
        real(dp) :: projected(3),tangent(2,3),movement(2),denom,amount,z

        visible=.false.
        offset=0
        projected=project_vertex(camera,origin)
        if(.not.camera_visible(camera,projected(3)))return
        movement=delta*projection_weight(camera,projected(3))/camera%scale
        tangent=projected_axes(camera,axes,origin)
        select case(axis)
        case(0)
            offset=matmul(transpose(axes),matmul(transpose(camera%basis(:2,:)),movement))
        case(1:3)
            denom=sum(tangent(:,axis)**2)
            if(denom<minimum**2.or.denom==0)return
            amount=dot_product(movement,tangent(:,axis))/denom
            offset(axis)=amount
        case(4)
            denom=tangent(1,1)*tangent(2,2)-tangent(2,1)*tangent(1,2)
            if(abs(denom)<minimum.or.denom==0)return
            offset(:2)=[tangent(2,2)*movement(1)-tangent(1,2)*movement(2), &
                tangent(1,1)*movement(2)-tangent(2,1)*movement(1)]/denom
        case default
            return
        end select
        if(camera%distance>0.and.axis/=0)then
            z=dot_product(camera%basis(3,:),matmul(axes,offset))
            denom=1+z/(camera%distance-projected(3))
            if(denom<=0)return
            if(.not.camera_visible(camera,projected(3)+z/denom))return
            offset=offset/denom
        end if
        visible=all(ieee_is_finite(offset))
    end subroutine
end module forcad_camera
