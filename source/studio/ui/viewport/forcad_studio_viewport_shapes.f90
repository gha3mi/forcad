module forcad_studio_viewport_shapes
    use forcad_studio_mesh_section, only: projected_front
    use forcad_core, only: grid
    use qt, only: QPainter, QPainterPath
    use forcad_studio_state, only: studio_t, dp, viewport_transform_t
    use forcad_render, only: camera_t => camera, &
        default_raster
    implicit none(type, external)
    private

    public :: screen_quad, project_points, project_into, preview_transform, draw_dot, paint_tensor_lines, append_tensor_path
    public :: volume_face_front, nearest_curve_parameter, nearest_quad_point
    public :: pick_sample_grid,segment_distance,nearest_projected_segment,draw_projected_path

    real(dp), parameter :: pick_radius=17.0_dp

    type :: screen_quad
        integer :: vertices(4), face, object
        real(dp) :: depth
        logical :: selected
        integer :: mesh_part, mesh_cell
    end type screen_quad

contains

    subroutine project_points(s,camera,projected,xyz,preview)
        type(studio_t),intent(in) :: s
        type(camera_t), intent(in) :: camera
        real(dp), intent(in) :: xyz(:,:)
        logical,intent(in),optional :: preview
        real(dp), allocatable, intent(out) :: projected(:,:)
        allocate(projected(3,size(xyz,2)))
        call project_into(s,camera,projected,xyz,preview)
    end subroutine project_points

    subroutine project_into(s,camera,projected,xyz,preview)
        type(studio_t),intent(in) :: s
        type(camera_t),intent(in) :: camera
        real(dp),intent(in) :: xyz(:,:)
        logical,intent(in),optional :: preview
        real(dp),intent(out) :: projected(:,:)
        integer :: point
        logical :: moving
        real(dp) :: position(3)

        moving=.false.
        if(present(preview))moving=preview
        if(moving)then
            do point=1,size(xyz,2)
                position=preview_transform(s%transform_drag,xyz(:,point))
                projected(:,point)=camera%project(position)
            end do
        else
            call camera%project_points(xyz,projected)
        end if
    end subroutine project_into

    pure function preview_transform(drag,position) result(moved)
        type(viewport_transform_t),intent(in) :: drag
        real(dp),intent(in) :: position(3)
        real(dp) :: moved(3)

        ! Transform only display samples. The edit is published through ForCAD on release.
        moved=drag%pivot+matmul(drag%linear,position-drag%pivot)+drag%offset
    end function preview_transform

    pure real(dp) function segment_distance(click,a,b) result(distance)
        real(dp),intent(in) :: click(2),a(2),b(2)
        real(dp) :: segment(2),length,t

        segment=b-a
        length=sum(segment**2)
        t=0.0_dp
        if(length>0.0_dp)t=max(0.0_dp,min(1.0_dp,dot_product(click-a,segment)/length))
        distance=norm2(click-a-t*segment)
    end function segment_distance

    subroutine draw_dot(painter,center,radius)
        type(QPainter), intent(inout) :: painter
        real(dp), intent(in) :: center(2),radius
        call painter%drawEllipse(center(1)-radius,center(2)-radius,2.0_dp*radius,2.0_dp*radius)
    end subroutine draw_dot

    subroutine paint_tensor_lines(painter,projected,counts,axes,line_limit,boundary_only,visible_faces,camera)
        type(camera_t),intent(in),optional :: camera
        type(QPainter), intent(inout) :: painter
        real(dp), intent(in) :: projected(:,:)
        integer, intent(in) :: counts(3),line_limit
        logical, intent(in) :: axes(3),boundary_only
        logical, intent(in), optional :: visible_faces(6)

        call trace_tensor_lines(projected,counts,axes,line_limit,boundary_only,visible_faces,painter=painter,camera=camera)
    end subroutine paint_tensor_lines

    subroutine append_tensor_path(path,projected,counts,axes,camera)
        type(camera_t),intent(in) :: camera
        type(QPainterPath), intent(inout) :: path
        real(dp), intent(in) :: projected(:,:)
        integer, intent(in) :: counts(3)
        logical, intent(in) :: axes(3)

        call trace_tensor_lines(projected,counts,axes,maxval(counts),.false.,path=path,camera=camera)
    end subroutine append_tensor_path

    subroutine trace_tensor_lines(projected,counts,axes,line_limit,boundary_only,visible_faces,painter,path,camera)
        type(camera_t),intent(in),optional :: camera
        type(QPainter), intent(inout), optional :: painter
        real(dp), intent(in) :: projected(:,:)
        integer, intent(in) :: counts(3),line_limit
        logical, intent(in) :: axes(3),boundary_only
        logical, intent(in), optional :: visible_faces(6)
        type(QPainterPath), intent(inout), optional :: path
        integer :: stride(3),axis,first,second,i,j,lines_along_first,lines_along_second
        integer :: index_first,index_second,base,last,step,point
        real(dp) :: a(3),b(3)
        logical :: visible,clip

        clip=.false.
        if(present(camera))then
            if(camera%distance>0)clip=.not.camera%is_visible(maxval(projected(3,:)))
        end if

        stride=[1,counts(1),counts(1)*counts(2)]
        do axis=1,3
            if (.not.axes(axis).or.counts(axis)<2) cycle
            first=mod(axis,3)+1
            second=mod(axis+1,3)+1
            lines_along_first=min(line_limit,counts(first)-1)
            lines_along_second=min(line_limit,counts(second)-1)
            step=stride(axis)
            do j=0,lines_along_second
                index_second=j*(counts(second)-1)/max(1,lines_along_second)
                do i=0,lines_along_first
                    if (boundary_only.and.i>0.and.i<lines_along_first.and.j>0.and.j<lines_along_second) cycle
                    if(present(visible_faces))then
                        if(.not.((i==0.and.visible_faces(2*first-1)).or. &
                            (i==lines_along_first.and.visible_faces(2*first)).or. &
                            (j==0.and.visible_faces(2*second-1)).or. &
                            (j==lines_along_second.and.visible_faces(2*second))))cycle
                    end if
                    index_first=i*(counts(first)-1)/max(1,lines_along_first)
                    base=1+index_first*stride(first)+index_second*stride(second)
                    last=base+(counts(axis)-1)*step
                    if(clip)then
                        do point=base+step,last,step
                            a=projected(:,point-step)
                            b=projected(:,point)
                            call camera%clip_segment(a,b,visible)
                            if(.not.visible)cycle
                            if(present(path))then
                                call path%moveTo(a(1),a(2))
                                call path%lineTo(b(1),b(2))
                            else
                                call painter%drawLine(a(1),a(2),b(1),b(2))
                            end if
                        end do
                    else if(present(path))then
                        call path%moveTo(projected(1,base),projected(2,base))
                        do point=base+step,last,step
                            call path%lineTo(projected(1,point),projected(2,point))
                        end do
                    else
                        call painter%drawPolyline(projected(1,base:last:step),projected(2,base:last:step))
                    end if
                end do
            end do
        end do
    end subroutine trace_tensor_lines

    pure logical function volume_face_front(camera,points,counts,side,lower,upper) result(front)
        type(camera_t),intent(in) :: camera
        real(dp), intent(in) :: points(:,:)
        integer, intent(in) :: counts(3),side
        integer, intent(in), optional :: lower(3),upper(3)
        integer :: axis,first,second,base,inward,stride(3),origin(3),span(3)

        origin=0
        if(present(lower))origin=lower
        span=counts-1-origin
        if(present(upper))span=upper-origin
        stride=[1,counts(1),product(counts(:2))]
        axis=(side+1)/2; first=mod(axis,3)+1; second=mod(axis+1,3)+1
        base=1+sum(origin*stride)+(span(first)-1)/2*stride(first)+(span(second)-1)/2*stride(second)
        inward=stride(axis)
        if(mod(side,2)==0)then
            base=base+span(axis)*stride(axis)
            inward=-inward
        end if
        front=projected_front(points(:,base),points(:,base+stride(first)),points(:,base+stride(second)), &
            points(:,base+inward),camera)
    end function volume_face_front


    subroutine draw_projected_path(painter,camera,points)
        type(QPainter),intent(inout) :: painter
        type(camera_t),intent(in) :: camera
        real(dp),intent(in) :: points(:,:)
        integer :: i
        real(dp) :: a(3),b(3)
        logical :: visible

        if(size(points,2)<2)return
        if(camera%distance>0)then
            if(.not.camera%is_visible(maxval(points(3,:))))then
                do i=2,size(points,2)
                    a=points(:,i-1)
                    b=points(:,i)
                    call camera%clip_segment(a,b,visible)
                    if(visible)call painter%drawLine(a(1),a(2),b(1),b(2))
                end do
                return
            end if
        end if
        if(size(points,2)==2)then
            call painter%drawLine(points(1,1),points(2,1),points(1,2),points(2,2))
        else
            call painter%drawPolyline(points(1,:),points(2,:))
        end if
    end subroutine draw_projected_path

    ! Pick in pixels, then recover the fraction on the original model segment.
    pure subroutine nearest_projected_segment(camera,click,first,last,distance,fraction)
        type(camera_t),intent(in) :: camera
        real(dp),intent(in) :: first(3),last(3),click(2)
        real(dp),intent(out) :: distance,fraction
        real(dp) :: a(3),b(3),delta(2),offset(2),length_squared,ends(2)
        logical :: visible

        a=first
        b=last
        fraction=0
        if(camera%distance>0)then
            call camera%clip_segment(a,b,visible,ends)
            if(.not.visible)then
                distance=huge(distance)
                return
            end if
        end if
        delta=b(:2)-a(:2)
        length_squared=sum(delta**2)
        offset=click-a(:2)
        if(length_squared>=1.0e-8_dp)fraction=max(0.0_dp,min(1.0_dp,dot_product(offset,delta)/length_squared))
        distance=sum((offset-fraction*delta)**2)
        if(camera%distance>0)fraction=ends(1)+(ends(2)-ends(1))*camera%projected_fraction(a(3),b(3),fraction)
    end subroutine nearest_projected_segment

    subroutine nearest_curve_parameter(camera,projected,click,u,hit,distance_squared,view_depth)
        type(camera_t),intent(in) :: camera
        real(dp), intent(in) :: projected(:,:),click(2)
        real(dp), intent(out) :: u
        logical, intent(out) :: hit
        real(dp), intent(out), optional :: distance_squared,view_depth
        real(dp) :: fraction,distance,nearest,depth,nearest_depth
        integer :: segment

        nearest=pick_radius**2
        nearest_depth=-huge(1.0_dp)
        hit=.false.
        u=0.0_dp
        if(size(projected,2)==1)then
            nearest=sum((click-projected(:2,1))**2)
            nearest_depth=projected(3,1)
            hit=nearest<=pick_radius**2.and.camera%is_visible(nearest_depth)
        end if
        do segment=1,size(projected,2)-1
            call nearest_projected_segment(camera,click,projected(:,segment),projected(:,segment+1),distance,fraction)
            if (distance>nearest) cycle
            depth=(1.0_dp-fraction)*projected(3,segment)+fraction*projected(3,segment+1)
            if (distance==nearest.and.depth<=nearest_depth) cycle
            nearest=distance; nearest_depth=depth
            u=(real(segment-1,dp)+fraction)/real(size(projected,2)-1,dp)
            hit=.true.
        end do
        if(present(distance_squared))distance_squared=nearest
        if(present(view_depth))view_depth=nearest_depth
    end subroutine nearest_curve_parameter

    subroutine nearest_quad_point(camera,points,click,limit,weight,distance)
        type(camera_t),intent(in) :: camera
        real(dp),intent(in) :: points(3,4),click(2),limit
        real(dp),intent(out) :: weight(4),distance
        real(dp) :: depth,fraction,d
        logical :: hit
        integer :: i,j

        call default_raster%projected_face_hit(points,click,weight,depth,hit,camera=camera)
        distance=0.0_dp
        if(hit)return
        distance=huge(distance)
        do i=1,4
            j=mod(i,4)+1
            call nearest_projected_segment(camera,click,points(:,i),points(:,j),d,fraction)
            if(d>limit.or.d>=distance)cycle
            distance=d
            weight=0
            weight(i)=1-fraction
            weight(j)=fraction
        end do
    end subroutine nearest_quad_point

    subroutine pick_sample_grid(camera,projected,nu,nv,click,uv,hit)
        type(camera_t),intent(in) :: camera
        real(dp), intent(in) :: projected(:,:),click(2)
        integer, intent(in) :: nu,nv
        real(dp), intent(out) :: uv(2)
        logical, intent(out) :: hit
        integer :: offsets(4),i,j,start,corners(4),nearest_node
        real(dp) :: depth,best_depth,weight(4),distance,nearest
        logical :: inside

        offsets=grid%quad_offsets(nu)
        hit=.false.
        uv=0.0_dp
        best_depth=-huge(1.0_dp)
        do j=1,nv-1
            do i=1,nu-1
                start=(j-1)*nu+i
                corners=start+offsets
                call default_raster%projected_face_hit(projected(:,corners),click,weight,depth,inside,camera=camera)
                if(.not.inside.or.depth<best_depth)cycle
                best_depth=depth
                uv=[(i-1+weight(2)+weight(3))/(nu-1),(j-1+weight(3)+weight(4))/(nv-1)]
                hit=.true.
            end do
        end do
        if (hit) return

        ! Near a boundary or edge-on view, allow snapping to the closest sample.
        nearest=pick_radius**2
        nearest_node=0
        do i=1,size(projected,2)
            if(.not.camera%is_visible(projected(3,i)))cycle
            distance=sum((projected(:2,i)-click)**2)
            if (distance>=nearest) cycle
            nearest=distance
            nearest_node=i
        end do
        if (nearest_node==0) return
        uv=[real(mod(nearest_node-1,nu),dp)/real(nu-1,dp),real((nearest_node-1)/nu,dp)/real(nv-1,dp)]
        hit=.true.
    end subroutine pick_sample_grid

end module forcad_studio_viewport_shapes
