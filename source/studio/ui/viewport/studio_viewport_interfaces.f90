module studio_viewport_interfaces
    use forcad_camera, only: camera_visible,clip_projected_polygon,projected_bounds
    use qt, only: QPainter,QColor,QPen,Qt_NoPen,Qt_SolidLine,Qt_DashLine,QPainter_Antialiasing,Qt_AlignCenter
    use studio_state, only: studio_t,dp,scene_patch_drawn
    use studio_interface_display, only: interface_path,interface_visible,join_labels,join_colors,free_join,invalid_join,ambiguous_join
    use studio_multipatch, only: multipatch_join
    use studio_multipatch_collection, only: count_multipatches
    use studio_multipatch_dialog, only: continuity_text,side_text,member_text,orientation_text
    use studio_presentation_text, only: integer_text
    use studio_viewport_scene, only: projected_patch,projected_edge,projected_face_axes
    use studio_viewport_camera, only: viewport_camera,prepare_camera,clear_fit_bounds
    use studio_viewport_primitives, only: draw_dot,project_points,paint_tensor_lines,nearest_projected_segment,draw_projected_path
    implicit none(type,external)
    private
    public :: paint_interfaces,paint_interface_focus,interface_hit,interface_description,interface_sides,legend_boxes

contains

    function interface_sides(s,kind,join,compact) result(label)
        use qt,only: QFontMetrics,Qt_ElideMiddle
        type(studio_t),intent(in) :: s
        integer,intent(in) :: kind
        type(multipatch_join),intent(in) :: join
        logical,intent(in) :: compact
        character(:),allocatable :: label,a,b
        type(QFontMetrics) :: metrics

        a=member_text(kind,join%patch_a,s%document%patches)
        b=member_text(kind,join%patch_b,s%document%patches)
        if(compact)then
            metrics=QFontMetrics(s%join_bar%sides%font())
            a=metrics%elidedText(a,Qt_ElideMiddle,78)
            b=metrics%elidedText(b,Qt_ElideMiddle,78)
            call metrics%delete()
        end if
        label=a//' '//side_text(join%side_a)//' ↔ '//b//' '//side_text(join%side_b)
    end function

    function interface_description(s,index) result(label)
        type(studio_t),intent(in) :: s
        integer,intent(in) :: index
        character(:),allocatable :: label
        type(multipatch_join) :: join
        integer :: kind,tag

        label=''
        if(.not.active(s))return
        associate(view=>s%join_view,draft=>s%document%multipatches%groups(s%selected_multipatch)%definition)
            if(index<1.or.index>size(view%category))return
            kind=draft%kind
            tag=view%category(index)
            if(index<=view%stored)then
                join=draft%joins(index)
                label=continuity_text(join)
                if(tag==invalid_join)then
                    label=label//' requested · Invalid'
                else if(tag==ambiguous_join)then
                    label=label//' requested · Ambiguous'
                else if(tag/=free_join)then
                    label=label//' · Verified'
                end if
            else
                join=view%extra(index-view%stored)
                label=trim(join_labels(tag))//' · No saved join'
            end if
        end associate
        label=label//' · '//interface_sides(s,kind,join,.false.)
        if(kind>1)label=label//' · '//orientation_text(kind,join)
    end function

    logical function active(s)
        type(studio_t),intent(in) :: s
        active=s%selected_multipatch>0.and.s%join_view%group==s%selected_multipatch.and.s%display%geometry.and. &
            s%join_view%mode/=0.and.allocated(s%join_view%category).and.s%selected_multipatch<=count_multipatches(s%document%multipatches)
    end function

    subroutine paint_interfaces(camera,painter,s,objects,show_guides,paths)
        type(viewport_camera),intent(in) :: camera
        type(QPainter),intent(inout) :: painter
        type(studio_t),intent(in) :: s
        type(projected_patch),intent(in) :: objects(:)
        logical,intent(in) :: show_guides(:)
        type(interface_path),allocatable,intent(out),optional :: paths(:)
        type(interface_path),allocatable :: lines(:)
        integer,allocatable :: visible(:)
        integer :: id,i,kind,n,tag,total
        logical :: enabled

        id=s%selected_multipatch
        if(id<=0.or.id>count_multipatches(s%document%multipatches).or..not.s%display%geometry)return
        enabled=active(s)
        associate(group=>s%document%multipatches%groups(id),view=>s%join_view)
            if(.not.enabled.and.group%validation%valid)return
            kind=group%definition%kind
            if(.not.allocated(s%document%scene%catalog(kind)%entries))return
            allocate(visible(size(s%document%scene%catalog(kind)%entries)),source=0)
            do i=1,size(objects)
                if(.not.show_guides(i).or.objects(i)%kind/=kind.or..not.objects(i)%group_member)cycle
                if(objects(i)%variant>0)visible(objects(i)%variant)=i
            end do
            n=0
            if(allocated(group%definition%joins))n=size(group%definition%joins)
            total=n
            if(enabled)total=size(view%category)
            allocate(lines(2*total))
            call painter%save()
            call painter%setRenderHint(QPainter_Antialiasing)
            do i=1,total
                if(enabled)then
                    tag=view%category(i)
                    if(.not.interface_visible(view,tag))cycle
                else
                    if(.not.allocated(group%validation%joins))cycle
                    if(i>size(group%validation%joins))cycle
                    if(group%validation%joins(i)%valid)cycle
                    tag=invalid_join
                end if
                if(i<=n)then
                    call add_pair(group%definition%joins(i))
                else
                    call add_pair(view%extra(i-n))
                end if
            end do
            call painter%restore()
            if(enabled.and.present(paths))call move_alloc(lines,paths)
        end associate
    contains
        subroutine add_pair(join)
            type(multipatch_join),intent(in) :: join
            integer :: first,second
            first=0
            second=0
            if(join%patch_a>0.and.join%patch_a<=size(visible))first=visible(join%patch_a)
            if(join%patch_b>0.and.join%patch_b<=size(visible))second=visible(join%patch_b)
            if(first>0)call add_side(first,join%side_a,2*i-1)
            if(second>0.and.(first==0.or.tag==free_join.or.tag==invalid_join))call add_side(second,join%side_b,2*i)
        end subroutine

        subroutine add_side(object,side,slot)
            integer,intent(in) :: object,side,slot
            integer :: counts(2),axes(2),nx,ny,k,endpoint
            if(side<1.or.side>2*kind)return
            associate(line=>lines(slot),patch=>objects(object))
                select case(kind)
                case(1)
                    endpoint=merge(1,size(patch%points,2),side==1)
                    line%points=patch%points(:,endpoint:endpoint)
                case(2)
                    line%points=projected_edge(patch,side,axes)
                case(3)
                    if(.not.allocated(patch%boundary(side)%points))return
                    call projected_face_axes(patch,side,axes,counts)
                    nx=counts(1)
                    ny=counts(2)
                    if(min(nx,ny)<2)return
                    associate(face=>patch%boundary(side)%points)
                        line%points=face(:,[(k,k=1,nx),(k,k=2*nx,nx*ny,nx),(k,k=nx*ny-1,nx*(ny-1)+1,-1), &
                            (k,k=nx*(ny-2)+1,1,-nx)])
                    end associate
                case default
                    return
                end select
                if(size(line%points,2)==0)return
                line%index=i
                line%bounds=projected_bounds(camera,line%points)
                call draw_join(camera,painter,line%points,tag,.false.,kind)
            end associate
        end subroutine
    end subroutine

    subroutine draw_join(camera,painter,points,tag,focus,kind)
        type(viewport_camera),intent(in) :: camera
        type(QPainter),intent(inout) :: painter
        real(dp),intent(in) :: points(:,:)
        integer,intent(in) :: tag,kind
        logical,intent(in) :: focus
        type(QColor) :: ink
        real(dp) :: width
        real(dp),allocatable :: polygon(:,:)
        integer :: style,n

        if(.not.camera_visible(camera,minval(points(3,:))))return
        ink=QColor(join_colors(tag))
        width=merge(3.2_dp,merge(2.6_dp,1.9_dp,tag>=invalid_join),focus)
        style=merge(Qt_DashLine,Qt_SolidLine,tag==free_join.or.tag>=invalid_join)
        if(kind==1)then
            call painter%setPen(QPen(QColor('#0d1b27'),1.8_dp))
            call painter%setBrush(ink)
            call draw_dot(painter,points(:2,1),merge(7.0_dp,4.7_dp,focus))
        else
            if(kind==3)then
                call painter%setPen(QPen(style=Qt_NoPen))
                call painter%setOpacity(merge(0.35_dp,0.055_dp,focus))
                call painter%setBrush(ink)
                if(.not.camera_visible(camera,maxval(points(3,:))))then
                    allocate(polygon(3,2*size(points,2)))
                    call clip_projected_polygon(camera,points,polygon,n)
                    if(n>=3)call painter%drawPolygon(polygon(1,:n),polygon(2,:n))
                else
                    call painter%drawPolygon(points(1,:),points(2,:))
                end if
                call painter%setOpacity(1.0_dp)
            end if
            call painter%setPen(QPen(QColor(9,21,30,190),width+1.6_dp))
            call draw_projected_path(painter,camera,points)
            call painter%setPen(QPen(ink,width,style))
            call draw_projected_path(painter,camera,points)
        end if
    end subroutine

    subroutine legend_boxes(s,boxes)
        type(studio_t),intent(in) :: s
        real(dp),intent(out) :: boxes(4,size(join_labels))
        real(dp) :: bounds(4),x,y,w
        integer :: i
        boxes=0
        if(.not.active(s))return
        bounds=clear_fit_bounds(s)
        x=bounds(1)
        y=bounds(2)
        do i=1,size(join_labels)
            if(s%join_view%totals(i)==0)cycle
            w=48+7*len_trim(join_labels(i))+8*len(integer_text(s%join_view%totals(i)))
            if(x>bounds(1).and.x+w>bounds(3))then
                x=bounds(1)
                y=y+27
            end if
            boxes(:,i)=[x,y,w,24.0_dp]
            x=x+w+3
        end do
    end subroutine

    integer function interface_hit(s,x,y) result(hit)
        type(studio_t),intent(in) :: s
        real(dp),intent(in) :: x,y
        type(viewport_camera) :: camera
        real(dp) :: boxes(4,size(join_labels)),d,best,t
        integer :: i,j

        hit=0
        if(.not.active(s))return
        call legend_boxes(s,boxes)
        do i=1,size(join_labels)
            if(boxes(3,i)<=0)cycle
            if(x<boxes(1,i).or.x>sum(boxes([1,3],i)))cycle
            if(y<boxes(2,i).or.y>sum(boxes([2,4],i)))cycle
            hit=-i
            return
        end do
        if(.not.allocated(s%interface_paths))return
        if(s%surface%boolProperty('studioSceneNeedsPaint'))return
        if(s%lens%perspective)then
            if(.not.prepare_camera(s,camera))return
        end if
        best=6.5_dp
        do i=1,size(s%interface_paths)
            associate(line=>s%interface_paths(i))
                if(line%index==0.or.line%index>size(s%join_view%category))cycle
                if(any([x,y]<line%bounds(:2)-best).or.any([x,y]>line%bounds(3:)+best))cycle
                do j=1,size(line%points,2)
                    call nearest_projected_segment(camera,[x,y],line%points(:,max(j-1,1)),line%points(:,j),d,t)
                    d=sqrt(d)
                    if(d>=best)cycle
                    best=d
                    hit=line%index
                end do
            end associate
        end do
    end function

    subroutine paint_interface_focus(painter,s)
        type(QPainter),intent(inout) :: painter
        type(studio_t),intent(in) :: s
        type(viewport_camera) :: camera
        type(multipatch_join) :: join
        real(dp) :: boxes(4,size(join_labels)),x,y,w
        real(dp),allocatable :: points(:,:)
        integer :: i,focus,tag,kind,id,slot
        logical :: chosen

        if(.not.active(s))return
        call painter%save()
        call painter%setRenderHint(QPainter_Antialiasing)
        associate(view=>s%join_view,draft=>s%document%multipatches%groups(s%selected_multipatch)%definition)
            focus=merge(view%hover,view%selected,view%hover>0)
            kind=draft%kind
            if(focus>0.and.focus<=size(view%category))then
                if(.not.interface_visible(view,view%category(focus)))focus=0
            end if
            if(focus>0.and.focus<=size(view%category).and.allocated(s%interface_paths))then
                tag=view%category(focus)
                if(focus<=view%stored)then
                    join=draft%joins(focus)
                else
                    join=view%extra(focus-view%stored)
                end if
                if(prepare_camera(s,camera))then
                    call painter%setPen(QPen(QColor(220,237,251,164),1.2_dp))
                    do i=1,2
                        id=merge(join%patch_a,join%patch_b,i==1)
                        if(.not.scene_patch_drawn(s,kind,id))cycle
                        associate(patch=>s%document%scene%catalog(kind)%entries(id)%patch)
                            call project_points(s,camera,points,patch%points)
                            call paint_tensor_lines(painter,points,patch%sample_counts,[.true.,.true.,.true.],1,.true.,camera=camera)
                        end associate
                    end do
                end if
                do slot=2*focus-1,min(2*focus,size(s%interface_paths))
                    if(s%interface_paths(slot)%index/=focus)cycle
                    call draw_join(camera,painter,s%interface_paths(slot)%points,tag,.true.,kind)
                end do
            end if
            call legend_boxes(s,boxes)
            do i=1,size(join_labels)
                if(boxes(3,i)==0)cycle
                x=boxes(1,i)
                y=boxes(2,i)
                w=boxes(3,i)
                chosen=view%filter==i.or.view%hover==-i
                call painter%fillRect(x,y,w,24.0_dp,QColor(18,34,46,242))
                call painter%fillRect(x,y,3.0_dp,24.0_dp,QColor(join_colors(i)))
                if(chosen)call painter%fillRect(x,y+22,w,2.0_dp,QColor(join_colors(i)))
                call painter%setPen(QPen(QColor(join_colors(i)),1.0_dp))
                call painter%drawText(x+3,y,w-3,24.0_dp,Qt_AlignCenter, &
                    trim(join_labels(i))//' · '//integer_text(view%totals(i)))
            end do
        end associate
        call painter%restore()
    end subroutine
end module studio_viewport_interfaces
