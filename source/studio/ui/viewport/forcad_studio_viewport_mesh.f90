module forcad_studio_viewport_mesh
    use forcad_studio_playback, only: set_workspace_time,sync_time_controls
    use forcad_studio_view_options, only: opt_edge,view_options_t,view_fields,opt_mesh_color,opt_mesh_width,opt_mesh_alpha, &
        opt_select_color,opt_select_width,opt_select_alpha
    use forcad_core, only: mesh_quad_nodes => quad_perimeter, algebra, frame_t => frame
    use, intrinsic :: iso_fortran_env,only: int64
    use forcad_studio_display_cache,only: projected_mesh_part,mesh_display_buffer,mesh_display_part,exterior_quad
    use forcad_studio_system_memory,only: operation_memory_budget
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
    use qt, only: QBrush, QColor, QPainter, QPen, Qt_DashLine, Qt_NoBrush, QFont, Qt_AlignCenter
    use forcad_studio_scene,only: scene_has_entry
    use forcad_studio_labels,only: integer_text, compact_scalar
    use forcad_studio_viewport_camera, only: clear_fit_bounds, prepare_camera, workspace_view_hit, &
        active_field_mesh, mesh_drawable, mesh_volume_limits, rotate_for_view, project_mesh_vertices, project_viewport_box, &
        viewport_clip_intersects, viewport_quad_intersects, viewport_thread_count
    use forcad_studio_edit_history,only: document_undo_stamp
    use forcad_studio_selection, only: selection_mesh, selection_target_t
    use forcad_studio_workspace_select, only: mesh_in_selection, mesh_cell_in_selection
    use forcad_studio_state, only: studio_t, dp, scene_patch_drawn, mesh_exterior, mesh_lattice, mesh_layer, viewport_wireframe, viewport_shaded
    use forcad_studio_mesh, only: studio_mesh_part
    use forcad_studio_patch_groups, only: multipatch_contains
    use forcad_studio_viewport_shapes, only: screen_quad, project_points, draw_dot, paint_tensor_lines, volume_face_front, &
        nearest_curve_parameter, preview_transform,draw_projected_path
    use forcad_studio_mesh_section, only: mesh_section_face, build_mesh_section, mesh_boundary_cells, mesh_hex_faces,projected_front
    use forcad_render, only: camera_t => camera, &
        default_raster
    implicit none(type, external)
    private

    public :: set_workspace_field_view, set_workspace_time, paint_field_legend
    public :: projected_mesh_part, project_visible_meshes, mesh_replaces_patch_fill, paint_mesh_layer_guides
    public :: mesh_section_position,prepare_mesh_display,mesh_ink_rgb,mesh_selection_rgb,mesh_alpha
    public :: paint_mesh_sizing_handles,press_mesh_sizing_handle

    type :: sizing_handle
        real(dp) :: anchor(2)=0,center(2)=0,half_width=0
        character(:),allocatable :: text
        logical :: mixed=.false.
    end type
    real(dp),parameter :: step_width=24.0_dp,half_height=13.0_dp
    character(*),parameter :: directions='UVW'
    character(7),parameter :: axis_colors(3)=['#8ce0db','#a2c7fb','#eda9da']
    public :: mesh_covered_patches,mesh_world_points,mesh_overlays_patch,mesh_exposes_interior,mesh_hidden_sides
    public :: paint_mesh_details, pick_mesh_cell, add_mesh_faces, mesh_face_color, mesh_section_face, mesh_section_color

    real(dp), parameter :: straight_grid_tolerance=1.0e-8_dp

contains

    subroutine set_workspace_field_view(s,item,name,component,palette,lower,upper,deformation,scale,err,mesh,global_range)
        use forcad_studio_document, only: attach_project, project_document
        use forcad_core, only: diagnostic
        type(studio_t), target, intent(inout) :: s
        type(selection_target_t), intent(in) :: item
        character(*), intent(in) :: name
        integer, optional, intent(in) :: component
        character(*), optional, intent(in) :: palette, deformation
        real(dp), optional, intent(in) :: lower, upper, scale
        type(diagnostic), intent(out) :: err
        type(selection_target_t), optional, intent(in) :: mesh
        logical, optional, intent(in) :: global_range
        type(project_document), target :: project

        call attach_project(project, s%document, s%viewport_settings)
        call project%set_field_view(item,name,component,palette,lower,upper,deformation,scale,mesh,global_range)
        err=project%err
        if (.not.err%ok) return
        if (s%document%field_visible()) then
            s%display%meshes=.true.
            s%mesh_shaded=.true.
            s%viewport_style=viewport_shaded
        end if
        call sync_time_controls(s)
        call s%surface%update()
    end subroutine set_workspace_field_view

    ! Use the same display RGB table as the unlit raster, including the
    ! single middle color of a constant field. Keep the HUD inside the canvas.
    subroutine paint_field_legend(painter,s)
        use qt, only: QLinearGradient, Qt_AlignLeft, Qt_AlignRight, Qt_AlignVCenter
        use forcad_studio_theme, only: studio_panel_fill, studio_frame_edge, studio_secondary_text
        type(QPainter), intent(inout) :: painter
        type(studio_t), intent(in) :: s
        type(QLinearGradient) :: ramp
        character(:), allocatable :: caption
        real(dp) :: bounds(4), x, y, width
        integer :: i, rgb(3), n, owner

        if (active_field_mesh(s)==0) return
        bounds=clear_fit_bounds(s)
        width=min(336.0_dp,max(192.0_dp,bounds(3)-bounds(1)-112),bounds(3)-bounds(1))
        if (width<192 .or. bounds(4)-bounds(2)<72) return
        x=0.5_dp*(bounds(1)+bounds(3)-width)
        y=bounds(4)-64
        associate (field=>s%document%field_view)
            caption=field%name
            if (field%component==0) then
                caption=caption//' · Magnitude'
            else
                owner=s%document%field_index(field%target)
                if(owner>0)then
                    associate(data=>s%document%fields%entries(owner)%data)
                        if(data%components(data%field_id(field%name))>1)then
                            caption=caption//' · Component '//integer_text(field%component)
                        end if
                    end associate
                end if
            end if
            if (allocated(field%units)) then
                if (len_trim(field%units)>0) caption=caption//' ['//field%units//']'
            end if
            if (allocated(field%deformation)) then
                if (len_trim(field%deformation)>0) caption=caption//' · ×'//compact_scalar(field%scale)
            end if
            call painter%save()
            call painter%setPen(QPen(QColor(studio_frame_edge),1.0_dp))
            call painter%setBrush(QColor(studio_panel_fill))
            call painter%drawRect(x,y,width,60.0_dp)
            call painter%setFont(QFont(family='Noto Sans',pointSize=9.0_dp))
            call painter%setPen(QPen(QColor(studio_secondary_text),1.0_dp))
            call painter%drawText(x+6,y+2,width-12,20.0_dp,Qt_AlignCenter,caption)
            n=size(field%colors,2)
            if (field%lower==field%upper) then
                rgb=field%colors(:,1+n/2)
                call painter%fillRect(x+10,y+24,width-20,10.0_dp,QColor(rgb(1),rgb(2),rgb(3)))
                call painter%drawText(x,y+36,width,20.0_dp,Qt_AlignCenter,compact_scalar(field%lower))
            else
                ramp=QLinearGradient(x+10,y,x+width-10,y)
                do i=1,n
                    rgb=field%colors(:,i)
                    call ramp%setColorAt(real(i-1,dp)/(n-1),QColor(rgb(1),rgb(2),rgb(3)))
                end do
                call painter%fillRect(x+10,y+24,width-20,10.0_dp,ramp)
                call ramp%delete()
                call painter%drawText(x+10,y+36,width/2-10,20.0_dp,ior(Qt_AlignLeft,Qt_AlignVCenter), &
                    compact_scalar(field%lower))
                call painter%drawText(x+width/2,y+36,width/2-10,20.0_dp,ior(Qt_AlignRight,Qt_AlignVCenter), &
                    compact_scalar(field%upper))
            end if
            call painter%restore()
        end associate
    end subroutine paint_field_legend

    subroutine mesh_sizing_handles(s,camera,handles)
        type(studio_t),intent(in) :: s
        type(camera_t),intent(in) :: camera
        type(sizing_handle),intent(out) :: handles(3)
        integer :: rank,id,axis,other,n(3),stride(3),first,last,corner,i,j,mid,value
        real(dp) :: bounds(4),p(3),a(3),b(3),offset(2),center(2),position(2),score,best,half(2)
        logical :: overlaps

        if(.not.s%mesh_tool%active.or.s%mesh_pick.or.s%transform_mode>0)return
        if(s%mesh_tool%linked%isChecked())return
        if(s%mesh_tool%physical%isChecked().or.s%tool%command/=0.or.allocated(s%deformation%draft))return
        if(s%section%mode/=0.or.s%mesh_view==mesh_layer)return
        associate(t=>s%mesh_tool)
            if(t%document/=s%document%document_revision.or.t%generation/=s%document%mesh_generation)return
            if(t%stamp/=document_undo_stamp(s%document))return
            rank=t%source%kind
            id=t%handle_patch
            if(.not.scene_has_entry(s%document%scene,rank,id))return
        end associate
        bounds=clear_fit_bounds(s)
        associate(patch=>s%document%scene%catalog(rank)%entries(id)%patch)
            if(.not.patch%valid.or..not.allocated(patch%points))return
            n=patch%sample_counts
            if(any(n(:rank)<2).or.product(n)/=size(patch%points,2))return
            stride=[1,n(1),n(1)*n(2)]
            p=camera%project(0.5_dp*(patch%world_bounds(:,1)+patch%world_bounds(:,2)))
            center=p(:2)
            do axis=1,rank
                associate(h=>handles(axis))
                    value=s%mesh_tool%counts(axis)%value()
                    h%mixed=value==0
                    h%text=directions(axis:axis)//'  '//integer_text(value)
                    if(h%mixed)then
                        associate(span=>s%mesh_tool%count_range(:,axis))
                            h%text=directions(axis:axis)//'  '//integer_text(span(1))
                            if(span(2)>span(1))h%text=h%text//'–'//integer_text(span(2))
                        end associate
                    end if
                    half=[max(25.0_dp,4.0_dp*len(h%text)+8.0_dp),half_height]
                    if(.not.h%mixed)half(1)=half(1)+step_width
                    if(any(bounds(3:)-bounds(:2)<2*half))cycle
                    best=-huge(1.0_dp)
                    do corner=0,2**(rank-1)-1
                        first=1
                        j=0
                        do other=1,rank
                            if(other==axis)cycle
                            if(btest(corner,j))first=first+(n(other)-1)*stride(other)
                            j=j+1
                        end do
                        last=first+(n(axis)-1)*stride(axis)
                        mid=first+((n(axis)-1)/2)*stride(axis)
                        a=camera%project(patch%points(:,first))
                        b=camera%project(patch%points(:,last))
                        p=camera%project(patch%points(:,mid))
                        if(mod(n(axis),2)==0)then
                            p=camera%project(0.5_dp*(patch%points(:,mid)+patch%points(:,mid+stride(axis))))
                        end if
                        if(.not.camera%is_visible(p(3)))cycle
                        if(any(p(:2)<bounds(:2)).or.any(p(:2)>bounds(3:)))cycle
                        if(norm2(a(:2)-p(:2))+norm2(b(:2)-p(:2))<24)cycle
                        offset=p(:2)-center
                        if(norm2(offset)<4.0_dp)offset=[b(2)-a(2),a(1)-b(1)]
                        if(norm2(offset)<1.0_dp)offset=[0.0_dp,-1.0_dp]
                        position=p(:2)+(half+31.0_dp)*offset/norm2(offset)
                        position=max(bounds(:2)+half,min(position,bounds(3:)-half))
                        if(all(abs(position-p(:2))<=half))cycle
                        overlaps=.false.
                        do i=1,axis-1
                            if(handles(i)%half_width==0)cycle
                            if(all(abs(position-handles(i)%center)<half+[handles(i)%half_width,half_height]+5))overlaps=.true.
                        end do
                        if(overlaps)cycle
                        score=norm2(p(:2)-center)+p(3)*camera%scale
                        if(score<=best)cycle
                        best=score
                        h%center=position
                        h%anchor=p(:2)
                        h%half_width=half(1)
                    end do
                end associate
            end do
        end associate
    end subroutine

    subroutine paint_mesh_sizing_handles(painter,s,camera)
        type(QPainter),intent(inout) :: painter
        type(studio_t),intent(in) :: s
        type(camera_t),intent(in) :: camera
        type(sizing_handle) :: handles(3)
        real(dp) :: x,y,width,height
        integer :: axis

        call mesh_sizing_handles(s,camera,handles)
        if(all(handles%half_width==0))return
        call painter%save()
        call painter%setFont(QFont(family='Noto Sans',pointSize=9.0_dp,bold=.true.))
        do axis=1,3
            associate(h=>handles(axis))
                if(h%half_width==0)cycle
                x=h%center(1)-h%half_width
                y=h%center(2)-half_height
                width=2*h%half_width
                height=2*half_height
                call painter%setPen(QPen(QColor(axis_colors(axis)),1.0_dp))
                call painter%setBrush(QColor('#162735'))
                call painter%drawLine(h%anchor(1),h%anchor(2),h%center(1),h%center(2))
                call draw_dot(painter,h%anchor,3.0_dp)
                call painter%drawRect(x,y,width,height)
                call painter%drawText(x,y,width,height,Qt_AlignCenter,h%text)
                if(h%mixed)cycle
                call painter%drawText(x,y,step_width,height,Qt_AlignCenter,'−')
                call painter%drawText(x+width-step_width,y,step_width,height,Qt_AlignCenter,'+')
            end associate
        end do
        call painter%restore()
    end subroutine

    logical function press_mesh_sizing_handle(s,x,y) result(hit)
        type(studio_t),intent(inout) :: s
        real(dp),intent(in) :: x,y
        type(camera_t) :: camera
        type(sizing_handle) :: handles(3)
        integer :: axis
        real(dp) :: dx

        hit=.false.
        if(.not.prepare_camera(s,camera))return
        call mesh_sizing_handles(s,camera,handles)
        do axis=1,3
            associate(h=>handles(axis),field=>s%mesh_tool%counts(axis))
                if(h%half_width==0.or.abs(y-h%center(2))>half_height)cycle
                dx=x-h%center(1)
                if(abs(dx)>h%half_width)cycle
                hit=.true.
                call field%setFocus()
                if(.not.h%mixed.and.abs(dx)>h%half_width-step_width)then
                    call field%setValue(field%value()+merge(1,-1,dx>0))
                end if
                if(h%mixed)then
                    call s%status%showMessage('Type one count for all patches or use Coarser and Finer to keep individual counts.',4000)
                else
                    call s%status%showMessage('Edit '//directions(axis:axis)//' cells for the selection · Updates automatically',2400)
                end if
                return
            end associate
        end do
    end function

    subroutine prepare_mesh_display(s)
        type(studio_t),intent(inout) :: s
        type(mesh_display_buffer),allocatable :: resized(:)
        integer :: i,j,n
        integer(int64) :: budget
        logical :: exterior

        n=s%document%mesh_count()
        exterior=s%mesh_shaded.and.s%mesh_view==mesh_exterior.and.s%section%mode==0.and. &
            s%viewport_style/=viewport_wireframe
        budget=-1
        associate(cache=>s%display_cache)
            if(cache%mesh_document/=s%document%document_revision.or.n==0)then
                if(allocated(cache%meshes))deallocate(cache%meshes)
                cache%mesh_document=s%document%document_revision
                cache%mesh_bytes=0
            end if
            if(n==0.or..not.s%display%meshes)return
            if(.not.allocated(cache%meshes))allocate(cache%meshes(n))
            if(size(cache%meshes)/=n)then
                allocate(resized(n))
                do i=1,min(n,size(cache%meshes))
                    resized(i)%revision=cache%meshes(i)%revision
                    resized(i)%bytes=cache%meshes(i)%bytes
                    call move_alloc(cache%meshes(i)%parts,resized(i)%parts)
                end do
                call move_alloc(resized,cache%meshes)
            end if
            cache%mesh_bytes=0
            do i=1,n
                associate(mesh=>s%document%meshes(i),buffer=>cache%meshes(i))
                    if(buffer%revision/=mesh%content_revision)buffer=mesh_display_buffer()
                    if(.not.mesh_drawable(s,i))cycle
                    if(.not.allocated(buffer%parts))then
                        allocate(buffer%parts(size(mesh%parts)))
                        buffer%revision=mesh%content_revision
                        do j=1,size(mesh%parts)
                            call mesh_bounds(mesh%parts(j),buffer%parts(j)%lower,buffer%parts(j)%upper)
                        end do
                    end if
                    if(.not.exterior.or.mesh%kind/=3.or.buffer%bytes/=0)cycle
                    if(budget<0)budget=operation_memory_budget()
                    do j=1,size(mesh%parts)
                        call build_exterior(mesh%parts(j),buffer%parts(j),budget,buffer%bytes)
                    end do
                end associate
            end do
            cache%mesh_bytes=sum(cache%meshes%bytes)
        end associate
    end subroutine

    subroutine build_exterior(piece,buffer,budget,bytes)
        type(studio_mesh_part),intent(in) :: piece
        type(mesh_display_part),intent(inout) :: buffer
        integer(int64),intent(inout) :: budget,bytes
        integer(int64) :: required,faces
        integer :: n(3),span(3),side,base,step(2),extent(2),i,j,k,id,cell,inside,nodes(4),status,vertices
        real(dp) :: normal(3),origin(3),orientation

        n=piece%samples
        if(any(n<3).or.size(piece%points,2)/=3)return
        span=n-1
        vertices=size(piece%points,1)-product(n-2)
        faces=2_int64*(int(span(1),int64)*span(2)+int(span(3),int64)*sum(span(:2)))
        required=faces*(storage_size(buffer%faces)/8)+ &
            int(vertices,int64)*(storage_size(0)/8)
        if(required>budget.or.vertices<=0.or.faces>huge(1))return
        allocate(buffer%nodes(vertices),stat=status)
        if(status/=0)return
        allocate(buffer%faces(faces),stat=status)
        if(status/=0)then
            deallocate(buffer%nodes)
            return
        end if
        ! Increasing tensor order preserves shared-edge blending at coincident pixels.
        id=0
        do k=0,span(3)
            do j=0,span(2)
                step(1)=merge(1,span(1),k==0.or.k==span(3).or.j==0.or.j==span(2))
                do i=0,span(1),step(1)
                    id=id+1
                    buffer%nodes(id)=1+i+n(1)*(j+n(2)*k)
                end do
            end do
        end do
        id=0
        do side=1,6
            call mesh_boundary_cells(n,[0,0,0],span,side,base,step,extent)
            do j=0,extent(2)-1
                do i=0,extent(1)-1
                    cell=base+i*step(1)+j*step(2)
                    nodes=piece%cells(cell,mesh_hex_faces(:,side))
                    inside=piece%cells(cell,merge(8,1,mod(side,2)==1))
                    origin=piece%points(nodes(1),:)
                    normal=algebra%cross(piece%points(nodes(2),:)-origin,piece%points(nodes(4),:)-origin)
                    orientation=dot_product(normal,piece%points(inside,:)-origin)
                    if(orientation>0)normal=-normal
                    if(orientation==0)normal=0
                    id=id+1
                    buffer%faces(id)=exterior_quad(shell_index(nodes,n(1),n(2),n(3)),cell,side,normal)
                end do
            end do
        end do
        bytes=bytes+required
        budget=budget-required
    end subroutine

    pure elemental integer function shell_index(node,nx,ny,nz) result(index)
        integer,intent(in) :: node,nx,ny,nz
        integer :: plane,row,column,skipped

        ! Subtract complete interior planes, then the omitted nodes in this plane.
        plane=(node-1)/(nx*ny)
        row=mod((node-1)/nx,ny)
        column=mod(node-1,nx)
        skipped=max(0,plane-1)*(nx-2)*(ny-2)
        if(plane>0.and.plane<nz-1)then
            skipped=skipped+max(0,row-1)*(nx-2)
            if(row>0.and.row<ny-1.and.column==nx-1)skipped=skipped+nx-2
        end if
        index=node-skipped
    end function

    subroutine project_visible_meshes(s,camera,moving,parts,clip,display,marked_only)
        logical,optional,intent(in) :: marked_only
        type(studio_t), intent(in) :: s
        type(camera_t), intent(in) :: camera
        logical, intent(in) :: moving
        type(projected_mesh_part), allocatable, intent(inout) :: parts(:)
        real(dp), intent(in), optional :: clip(4)
        logical,optional,intent(in) :: display
        logical :: cached,exterior,deformed
        integer :: field_id
        integer :: id,used,part_count,section_axis,i,part,counts(3),lower(3),upper(3),point,dimensions,y_column
        logical,allocatable :: visible(:)
        integer,allocatable :: targets(:,:)
        real(dp),allocatable :: world(:,:)
        real(dp) :: section_coordinate,section_normal(3),position(3)
        logical :: section_front,transform

        type(frame_t) :: frame

        if(allocated(parts))deallocate(parts)
        if(.not.s%display%meshes)then
            allocate(parts(0))
            return
        end if
        field_id=active_field_mesh(s)
        call mesh_section_position(s,frame,section_axis,section_coordinate)
        section_front=.false.
        if(section_axis>0)then
            section_normal=frame%axes(:,3)
            if(s%section%positive)section_normal=-section_normal
            if(camera%distance>0)then
                position=camera%center+camera%distance*camera%basis(3,:)
                section_front=dot_product(position-(frame%origin+frame%axes(:,3)*section_coordinate),section_normal)>0
            else
                section_normal=rotate_for_view(camera,section_normal)
                section_front=section_normal(3)>0.0_dp
            end if
        end if
        cached=.false.
        if(present(display))cached=display.and.allocated(s%display_cache%meshes)
        exterior=cached.and.section_axis==0.and.s%mesh_view==mesh_exterior.and.s%mesh_shaded.and. &
            s%viewport_style/=viewport_wireframe
        part_count=0
        allocate(visible(s%document%mesh_count()))
        do id=1,s%document%mesh_count()
            visible(id)=mesh_drawable(s,id)
            if(present(marked_only))then
                if(marked_only.and.visible(id))visible(id)=mesh_in_selection(s,id).or.s%canvas_gesture%viewport_mesh_hover(1)==id
            end if
            if(visible(id))part_count=part_count+size(s%document%meshes(id)%parts)
        end do
        allocate(targets(3,part_count))
        used=0
        do id=1,s%document%mesh_count()
            if(id/=s%selected_mesh)call collect_parts(id)
        end do
        if(s%selected_mesh>0)call collect_parts(s%selected_mesh)
        if(present(clip).and..not.moving)then
            !$omp parallel do default(none) schedule(static) if(used>=256) num_threads(viewport_thread_count(used,64)) &
            !$omp shared(s,camera,clip,targets,used,cached,field_id) private(id,part)
            do i=1,used
                id=targets(1,i)
                part=targets(2,i)
                if (id==field_id) then
                    associate(box=>s%document%field_view%parts(part))
                        if(allocated(box%displacement))then
                            if(.not.viewport_clip_intersects(project_viewport_box(camera,box%lower,box%upper),clip))targets(1,i)=0
                            cycle
                        end if
                    end associate
                end if
                if(cached)then
                    associate(box=>s%display_cache%meshes(id)%parts(part))
                        if(.not.viewport_clip_intersects(project_viewport_box(camera,box%lower,box%upper),clip))targets(1,i)=0
                    end associate
                else if(.not.mesh_part_intersects(camera,s%document%meshes(id)%parts(part),clip))then
                    targets(1,i)=0
                end if
            end do
            !$omp end parallel do
            part_count=used
            used=0
            do i=1,part_count
                if(targets(1,i)==0)cycle
                used=used+1
                targets(:,used)=targets(:,i)
            end do
        end if
        allocate(parts(used))
        !$omp parallel do default(none) schedule(static) if(used>=256) num_threads(viewport_thread_count(used,64)) &
        !$omp shared(s,frame,camera,moving,used,targets,parts,section_axis,section_coordinate,section_front,exterior,field_id) &
        !$omp private(id,part,counts,lower,upper,world,transform,dimensions,y_column,point,position,deformed)
        do i=1,used
            id=targets(1,i)
            part=targets(2,i)
            associate(mesh=>s%document%meshes(id),piece=>s%document%meshes(id)%parts(part),projected=>parts(i))
                counts=piece%samples
                call mesh_volume_limits(s,counts,lower,upper)
                projected%mesh=id
                projected%hidden_sides=targets(3,i)
                projected%part=part
                projected%field=id==field_id
                deformed=.false.
                if (projected%field) then
                    deformed=allocated(s%document%field_view%parts(part)%displacement)
                else
                    projected%overlay=mesh_overlays_patch(s,mesh%kind,piece%variant)
                end if
                projected%counts=counts
                projected%lower=lower
                projected%upper=upper

                transform=.false.
                if(moving)then
                    if(s%selected_multipatch>0)then
                        transform=multipatch_contains(s%document%multipatches,s%selected_multipatch,mesh%kind,piece%variant)
                    else
                        transform=s%live_scene%dimension==mesh%kind.and.s%live_scene%variant==piece%variant
                    end if
                end if
                if(section_axis>0.and.mesh%kind==3)then
                    world=mesh_world_points(s,piece,transform,part,deformed)
                    call project_points(s,camera,projected%points,world)
                    if (projected%field.and..not.s%document%field_view%cell) then
                        call build_mesh_section(world,projected%points,piece%cells,counts,lower,upper, &
                            frame,section_coordinate,s%section%positive,section_front,projected%section_faces,camera, &
                            projected%hidden_sides,s%document%field_view%parts(part)%values,projected%section_values)
                    else
                        call build_mesh_section(world,projected%points,piece%cells,counts,lower,upper, &
                            frame,section_coordinate,s%section%positive,section_front,projected%section_faces,camera,projected%hidden_sides)
                    end if
                else
                    dimensions=size(piece%points,2)
                    y_column=min(dimensions,2)
                    if(exterior.and..not.transform.and..not.deformed.and.mesh%kind==3)then
                        associate(buffer=>s%display_cache%meshes(id)%parts(part))
                            if(allocated(buffer%nodes))then
                                projected%exterior=.true.
                                allocate(projected%points(3,size(buffer%nodes)))
                                do point=1,size(buffer%nodes)
                                    position=real(piece%points(buffer%nodes(point),:),dp)
                                    projected%points(:,point)=camera%project(position)
                                end do
                                cycle
                            end if
                        end associate
                    end if
                    allocate(projected%points(3,size(piece%points,1)))
                    if(dimensions==3.and..not.transform.and..not.deformed)then
                        call project_mesh_vertices(camera,piece%points,projected%points)
                        cycle
                    end if
                    do point=1,size(piece%points,1)
                        position=[real(piece%points(point,1),dp), &
                            merge(real(piece%points(point,y_column),dp),0.0_dp,dimensions>=2), &
                            merge(real(piece%points(point,dimensions),dp),0.0_dp,dimensions==3)]
                        if(deformed)position=position+s%document%field_view%parts(part)%displacement(:,point)
                        if(transform)position=preview_transform(s%transform_drag,position)
                        projected%points(:,point)=camera%project(position)
                    end do
                end if
            end associate
        end do
        !$omp end parallel do
    contains
        subroutine collect_parts(mesh_id)
            integer, intent(in) :: mesh_id
            integer :: index

            if(mesh_id>size(visible))return
            if(.not.visible(mesh_id))return
            associate(mesh=>s%document%meshes(mesh_id))
                call mesh_hidden_sides(s,mesh_id,moving,targets(3,used+1:used+size(mesh%parts)))
                do index=1,size(mesh%parts)
                    used=used+1
                    targets(:2,used)=[mesh_id,index]
                end do
            end associate
        end subroutine collect_parts
    end subroutine project_visible_meshes

    logical function mesh_part_intersects(camera,part,clip) result(intersects)
        type(camera_t), intent(in) :: camera
        type(studio_mesh_part), intent(in) :: part
        real(dp), intent(in) :: clip(4)
        real(dp) :: lower(3),upper(3)
        call mesh_bounds(part,lower,upper)
        intersects=viewport_clip_intersects(project_viewport_box(camera,lower,upper),clip)
    end function mesh_part_intersects

    subroutine mesh_bounds(part,lower,upper)
        type(studio_mesh_part),intent(in) :: part
        real(dp),intent(out) :: lower(3),upper(3)
        integer :: axis,n

        lower=0.0_dp
        upper=0.0_dp
        n=size(part%points,2)
        do axis=1,n
            lower(axis)=minval(part%points(:,axis))
            upper(axis)=maxval(part%points(:,axis))
        end do
    end subroutine

    subroutine mesh_section_position(s,frame,axis,coordinate)
        type(frame_t),intent(out) :: frame
        type(studio_t), intent(in) :: s
        integer, intent(out) :: axis
        real(dp), intent(out) :: coordinate
        real(dp) :: lower,upper,fraction
        integer :: mesh,part,direction,node,field_id
        logical :: deformed
        real(dp) :: height

        axis=0
        coordinate=0.0_dp
        direction=s%section%mode
        if(direction==0)return
        frame=s%section%reference_frame(s%document%frames%current(),s%grid_plane)
        if(s%section%exact)then
            axis=direction
            coordinate=s%section%distance
            return
        end if
        if(.not.ieee_is_finite(s%section%fraction))return
        lower=huge(1.0_dp)
        upper=-huge(1.0_dp)
        field_id=active_field_mesh(s)
        do mesh=1,s%document%mesh_count()
            if(.not.mesh_drawable(s,mesh))cycle
            if(s%document%meshes(mesh)%kind/=3)cycle
            do part=1,size(s%document%meshes(mesh)%parts)
                associate(points=>s%document%meshes(mesh)%parts(part)%points)
                    if(size(points,2)/=3)cycle
                    deformed=mesh==field_id
                    if(deformed)deformed=allocated(s%document%field_view%parts(part)%displacement)
                    if(direction<=3.and.s%document%frames%active==0)then
                        if(deformed)then
                            lower=min(lower,s%document%field_view%parts(part)%lower(direction))
                            upper=max(upper,s%document%field_view%parts(part)%upper(direction))
                        else
                            lower=min(lower,real(minval(points(:,direction)),dp))
                            upper=max(upper,real(maxval(points(:,direction)),dp))
                        end if
                    else
                        do node=1,size(points,1)
                            if(deformed)then
                                height=frame%plane_distance(points(node,:)+s%document%field_view%parts(part)%displacement(:,node))
                            else
                                height=frame%plane_distance(points(node,:))
                            end if
                            lower=min(lower,height)
                            upper=max(upper,height)
                        end do
                    end if
                end associate
            end do
        end do
        if(upper<=lower.or..not.ieee_is_finite(lower).or..not.ieee_is_finite(upper))return
        fraction=max(0.0_dp,min(1.0_dp,s%section%fraction))
        coordinate=(1.0_dp-fraction)*lower+fraction*upper
        axis=direction
    end subroutine mesh_section_position

    ! Only interior inspection needs to remove the source volume's skin.
    ! Use the validated part-local joins. Only a shared mesh suppresses both
    ! copies of a face, and only while both neighbors contribute filled cells.
    subroutine mesh_hidden_sides(s,id,moving,hidden)
        use forcad_core, only: multipatch_volume, connection_t => connection
        type(studio_t),intent(in) :: s
        integer,intent(in) :: id
        logical,intent(in) :: moving
        integer,intent(out) :: hidden(:)
        type(connection_t) :: seam
        integer :: group,i,a,b,field_id

        hidden=0
        if(moving.or.s%mesh_view/=mesh_exterior.or..not.s%mesh_shaded.or.s%viewport_style==viewport_wireframe)return
        associate(mesh=>s%document%meshes(id))
            if(mesh%kind/=3.or..not.allocated(mesh%connected_cells).or..not.mesh%joins_current)return
            group=s%document%mesh_source(id)
            if(group<1)return
            if(.not.allocated(s%document%multipatches%groups(group)%native))return
            select type(assembly=>s%document%multipatches%groups(group)%native)
            type is(multipatch_volume)
                if(assembly%patch_count()/=size(hidden))return
                field_id=active_field_mesh(s)
                do i=1,assembly%connection_count()
                    seam=assembly%connection(i)
                    a=seam%patch_id_a()
                    b=seam%patch_id_b()
                    if (id/=field_id) then
                        if(mesh_overlays_patch(s,3,mesh%parts(a)%variant))cycle
                        if(mesh_overlays_patch(s,3,mesh%parts(b)%variant))cycle
                    end if
                    hidden(a)=ibset(hidden(a),seam%side_id_a()-1)
                    hidden(b)=ibset(hidden(b),seam%side_id_b()-1)
                end do
            end select
        end associate
    end subroutine mesh_hidden_sides

    logical function mesh_exposes_interior(s,kind) result(interior)
        type(studio_t),intent(in) :: s
        integer,intent(in) :: kind

        interior=s%display%meshes.and.kind==3.and.(s%mesh_view/=mesh_exterior.or.s%section%mode/=0)
    end function mesh_exposes_interior

    ! A visible CAD patch supplies the face, including its material. A mesh
    ! with a hidden source still has its own faces, even in a mixed assembly.
    logical function mesh_overlays_patch(s,kind,variant) result(overlay)
        type(studio_t),intent(in) :: s
        integer,intent(in) :: kind,variant

        overlay=.false.
        if(kind<2.or.mesh_exposes_interior(s,kind))return
        overlay=scene_patch_drawn(s,kind,variant)
    end function mesh_overlays_patch

    logical function mesh_replaces_patch_fill(s,kind,variant) result(replaces)
        type(studio_t), intent(in) :: s
        integer, intent(in) :: kind,variant
        integer :: id

        replaces=.false.
        id=active_field_mesh(s)
        if(id>0)then
            if(s%document%meshes(id)%kind==kind)replaces=any(s%document%meshes(id)%parts%variant==variant)
            if(replaces)return
        end if
        if(.not.mesh_exposes_interior(s,kind))return
        do id=1,s%document%mesh_count()
            if(s%document%meshes(id)%kind/=kind)cycle
            if(.not.mesh_drawable(s,id))cycle
            if(.not.any(s%document%meshes(id)%parts%variant==variant))cycle
            replaces=.true.
            return
        end do
    end function mesh_replaces_patch_fill

    subroutine mesh_covered_patches(s,covered)
        type(studio_t), intent(in) :: s
        logical, allocatable, intent(out) :: covered(:,:)
        integer :: id,kind,maximum,part,variant

        maximum=0
        do kind=1,size(s%document%scene%catalog)
            if(allocated(s%document%scene%catalog(kind)%entries))then
                maximum=max(maximum,size(s%document%scene%catalog(kind)%entries))
            end if
        end do
        allocate(covered(maximum,3),source=.false.)
        id=active_field_mesh(s)
        if(id>0)then
            associate(mesh=>s%document%meshes(id))
                do part=1,size(mesh%parts)
                    variant=mesh%parts(part)%variant
                    if(variant>=1.and.variant<=maximum)covered(variant,mesh%kind)=.true.
                end do
            end associate
        end if
        if(.not.mesh_exposes_interior(s,3))return
        do id=1,s%document%mesh_count()
            associate(mesh=>s%document%meshes(id))
                kind=mesh%kind
                if(kind/=3)cycle
                if(.not.mesh_drawable(s,id))cycle
                do part=1,size(mesh%parts)
                    variant=mesh%parts(part)%variant
                    if(variant>=1.and.variant<=maximum)covered(variant,kind)=.true.
                end do
            end associate
        end do
    end subroutine mesh_covered_patches

    function mesh_world_points(s,part,transform,index,deformed) result(world)
        integer, intent(in) :: index
        logical, intent(in) :: deformed
        type(studio_t), intent(in) :: s
        type(studio_mesh_part), intent(in) :: part
        logical, intent(in) :: transform
        real(dp), allocatable :: world(:,:)
        integer :: point

        allocate(world(3,size(part%points,1)),source=0.0_dp)
        world(:size(part%points,2),:)=transpose(real(part%points,dp))
        if(deformed)world=world+s%document%field_view%parts(index)%displacement
        if(transform)then
            do point=1,size(world,2)
                world(:,point)=preview_transform(s%transform_drag,world(:,point))
            end do
        end if
    end function mesh_world_points

    subroutine paint_mesh_layer_guides(camera,painter,s,parts)
        type(camera_t),intent(in) :: camera
        type(QPainter), intent(inout) :: painter
        type(studio_t), intent(in) :: s
        type(projected_mesh_part), intent(in) :: parts(:)
        integer :: i

        if(size(parts)==0.or.s%section%mode/=0)return
        call painter%save()
        call painter%setPen(QPen(QColor(124,173,189,115),0.9_dp,Qt_DashLine))
        do i=1,size(parts)
            associate(part=>parts(i))
                if(s%document%meshes(part%mesh)%kind/=3)cycle
                if(all(part%lower==0).and.all(part%upper==part%counts-1))cycle
                call paint_tensor_lines(painter,part%points,part%counts,[.true.,.true.,.true.],1,boundary_only=.true.,camera=camera)
            end associate
        end do
        call painter%restore()
    end subroutine paint_mesh_layer_guides

    pure function mesh_ink_rgb(options,automatic) result(rgb)
        type(view_options_t),intent(in) :: options
        integer,intent(in) :: automatic(3)
        integer :: rgb(3)

        rgb=automatic
        if(options%value(opt_mesh_color)>=0)rgb=options%rgb(opt_mesh_color)
    end function

    pure function mesh_selection_rgb(options,automatic) result(rgb)
        type(view_options_t),intent(in) :: options
        integer,intent(in) :: automatic(3)
        integer :: rgb(3)

        rgb=automatic
        if(options%value(opt_select_color)/=view_fields(opt_select_color)%initial)rgb=options%rgb(opt_select_color)
    end function

    ! Lattice guides and section outlines use different amounts of the same ink.
    pure integer function mesh_alpha(options,base) result(alpha)
        type(view_options_t),intent(in) :: options
        integer,intent(in) :: base
        alpha=min(255,nint(base*options%value(opt_mesh_alpha)/view_fields(opt_mesh_alpha)%initial))
    end function

    subroutine paint_mesh_details(camera,painter,s,parts)
        type(camera_t),intent(in) :: camera
        type(QPainter), intent(inout) :: painter
        type(studio_t), intent(in) :: s
        type(projected_mesh_part), intent(in) :: parts(:)
        type(QPen) :: wire,marker,shared_edge,lattice
        integer :: i,node,kind,alpha,cell,j,mesh_id,rgb(3),lattice_alpha
        real(dp) :: stroke
        logical :: selected,wireframe,new_mesh

        wireframe=s%viewport_style==viewport_wireframe
        selected=.false.
        stroke=1
        alpha=190
        mesh_id=0
        call painter%save()
        do i=1,size(parts)
            associate(part=>parts(i),mesh=>s%document%meshes(parts(i)%mesh))
                if(allocated(part%section_faces))cycle
                kind=mesh%kind
                new_mesh=part%mesh/=mesh_id
                if(new_mesh)then
                    mesh_id=part%mesh
                    selected=mesh_in_selection(s,mesh_id,whole_only=.true.).and.s%options%value(opt_select_alpha)>0
                    rgb=mesh_ink_rgb(s%options,[255,213,139])
                    alpha=mesh_alpha(s%options,merge(245,190,selected))
                    stroke=s%options%value(opt_mesh_width)
                    if(selected)then
                        rgb=mesh_selection_rgb(s%options,rgb)
                        alpha=s%options%alpha(opt_select_alpha,alpha)
                        stroke=stroke*s%options%value(opt_select_width)
                    end if
                    wire=QPen(QColor(rgb(1),rgb(2),rgb(3),alpha),merge(1.5_dp,1.0_dp,selected)*stroke)
                    shared_edge=QPen(QColor(rgb(1),rgb(2),rgb(3),alpha+(alpha*(255-alpha)+127)/255),wire%width)
                    if(kind==3.and.s%mesh_view==mesh_lattice)then
                        rgb=mesh_ink_rgb(s%options,[228,168,92])
                        if(selected)rgb=mesh_selection_rgb(s%options,rgb)
                        lattice_alpha=mesh_alpha(s%options,merge(103,70,selected))
                        if(selected)lattice_alpha=s%options%alpha(opt_select_alpha,lattice_alpha)
                        lattice=QPen(QColor(rgb(1),rgb(2),rgb(3),lattice_alpha),0.8_dp*stroke)
                    end if
                end if
                associate(points=>part%points,counts=>part%counts,lower=>part%lower,upper=>part%upper)
                    if(kind==3.and.s%mesh_view==mesh_lattice)then
                        call painter%setPen(lattice)
                        call paint_tensor_lines(painter,points,counts,[.true.,.true.,.true.], &
                            maxval(counts),boundary_only=.false.,camera=camera)
                    end if
                    if(s%mesh_shaded.and.kind>1.and..not.wireframe)cycle
                    if(wireframe.and.kind==3)then
                        call painter%setPen(shared_edge)
                        call paint_mesh_perimeter(camera,painter,points,counts,lower,upper,kind,straight_grid_tolerance)
                        call painter%setPen(wire)
                    else if(new_mesh.or.kind==1.or.s%mesh_view==mesh_lattice)then
                        call painter%setPen(wire)
                    end if
                    select case(kind)
                    case(1)
                        if(part%field)cycle
                        call draw_projected_path(painter,camera,points)
                        rgb=mesh_ink_rgb(s%options,[255,231,181])
                        if(selected)rgb=mesh_selection_rgb(s%options,rgb)
                        marker=QPen(QColor(rgb(1),rgb(2),rgb(3),alpha),1.3_dp*stroke)
                        call painter%setPen(marker)
                        if(alpha>0)then
                            call painter%setBrush(QColor('#172732'))
                            do node=1,size(points,2)
                                if(.not.camera%is_visible(points(3,node)))cycle
                                call draw_dot(painter,points(:2,node),merge(3.2_dp,2.7_dp,selected))
                            end do
                        end if
                    case(2)
                        call paint_mesh_grid(camera,painter,points,counts,[0,0,0],counts-1,kind,wireframe)
                    case(3)
                        call paint_mesh_grid(camera,painter,points,counts,lower,upper,kind,wireframe)
                    case default
                        cycle
                    end select
                    if(all(s%canvas_gesture%viewport_mesh_hover(:2)==[part%mesh,part%part]))then
                        cell=s%canvas_gesture%viewport_mesh_hover(3)
                        if(cell>=1.and.cell<=size(mesh%parts(part%part)%cells,1))then
                            call paint_mesh_cell(s%options,camera,painter,points,counts,mesh%parts(part%part)%cells(cell,:), &
                                kind,lower,upper,wireframe,hovered=.true.)
                        end if
                    end if
                    if(.not.selected)cycle
                    if(s%selection%is_set())then
                        do j=1,s%selection%count()
                            associate(target=>s%selection%at(j))
                                if(target%category/=selection_mesh.or.target%id/=part%mesh.or.target%part/=part%part)cycle
                                cell=target%item
                                if(cell<1.or.cell>size(mesh%parts(part%part)%cells,1))cycle
                                call paint_mesh_cell(s%options,camera,painter,points,counts,mesh%parts(part%part)%cells(cell,:), &
                                    kind,lower,upper,wireframe)
                            end associate
                        end do
                    else if(part%part==s%mesh_cell(1))then
                        cell=s%mesh_cell(2)
                        if(cell<1.or.cell>size(mesh%parts(part%part)%cells,1))cycle
                        call paint_mesh_cell(s%options,camera,painter,points,counts,mesh%parts(part%part)%cells(cell,:),kind,lower,upper,wireframe)
                    end if
                end associate
            end associate
        end do
        call painter%restore()
    end subroutine paint_mesh_details

    subroutine paint_mesh_cell(options,camera,painter,points,counts,nodes,kind,lower,upper,wireframe,hovered)
        type(view_options_t),intent(in) :: options
        type(camera_t),intent(in) :: camera
        type(QPainter), intent(inout) :: painter
        real(dp), intent(in) :: points(:,:)
        integer, intent(in) :: counts(3),nodes(:),kind,lower(3),upper(3)
        logical, intent(in) :: wireframe
        logical, optional, intent(in) :: hovered
        integer :: side,face(4)
        logical :: hover
        type(QColor) :: outline
        integer :: rgb(3)
        real(dp) :: stroke

        hover=.false.
        if(present(hovered))hover=hovered
        rgb=mesh_selection_rgb(options,[253,226,252])
        outline=QColor(rgb(1),rgb(2),rgb(3),options%alpha(opt_select_alpha))
        stroke=options%value(opt_select_width)
        if(hover)outline=QColor('#c4e6f4')
        call painter%save()
        call painter%setPen(QPen(outline,merge(1.5_dp,2.5_dp*stroke,hover)))
        if(wireframe.or.hover)then
            call painter%setBrush(QBrush(style=Qt_NoBrush))
        else
            rgb=mesh_selection_rgb(options,[204,98,222])
            call painter%setBrush(QColor(rgb(1),rgb(2),rgb(3),options%alpha(opt_select_alpha,164)))
        end if
        select case(kind)
        case(1)
            if(.not.hover)then
                rgb=mesh_selection_rgb(options,[146,77,187])
                call painter%setPen(QPen(QColor(rgb(1),rgb(2),rgb(3),options%alpha(opt_select_alpha,238)),7.0_dp*stroke))
                call draw_projected_path(painter,camera,points(:,nodes(:2)))
                call painter%setPen(QPen(outline,3.0_dp*stroke))
            end if
            call draw_projected_path(painter,camera,points(:,nodes(:2)))
        case(2)
            face=nodes(mesh_quad_nodes)
            call paint_face()
        case(3)
            do side=1,6
                if(wireframe)then
                    face=nodes(mesh_hex_faces(:,side))
                else
                    if(.not.mesh_boundary_face(camera,points,counts,nodes,side,lower,upper,face))cycle
                end if
                call paint_face()
            end do
        case default
            continue
        end select
        call painter%restore()
    contains
        subroutine paint_face()
            real(dp) :: polygon(3,8)
            integer :: count

            if(camera%distance>0)then
                call camera%clip_polygon(points(:,face),polygon,count)
                if(count>=3)call painter%drawPolygon(polygon(1,:count),polygon(2,:count))
            else
                call painter%drawPolygon(points(1,face),points(2,face))
            end if
        end subroutine
    end subroutine paint_mesh_cell

    subroutine paint_mesh_perimeter(camera,painter,points,counts,lower,upper,kind,tolerance)
        type(camera_t),intent(in) :: camera
        type(QPainter), intent(inout) :: painter
        real(dp), intent(in) :: points(:,:)
        integer, intent(in) :: counts(3),lower(3),upper(3),kind
        real(dp), intent(in) :: tolerance
        integer :: origin,stride(3),span(3),axis,across,a,b,corner,first,last

        stride=[1,counts(1),product(counts(:2))]
        span=upper-lower
        origin=1+sum(lower*stride)
        do axis=1,kind
            if(span(axis)<1)cycle
            do corner=0,2**(kind-1)-1
                first=origin
                b=0
                do across=1,kind
                    if(across==axis)cycle
                    a=merge(span(across),0,btest(corner,b))
                    first=first+a*stride(across)
                    b=b+1
                end do
                last=first+span(axis)*stride(axis)
                call paint_mesh_stroke(camera,painter,points,first,last,stride(axis),tolerance)
            end do
        end do
    end subroutine paint_mesh_perimeter

    subroutine paint_mesh_stroke(camera,painter,points,first,last,stride,tolerance)
        type(camera_t),intent(in) :: camera
        type(QPainter), intent(inout) :: painter
        real(dp), intent(in) :: points(:,:),tolerance
        integer, intent(in) :: first,last,stride

        if(camera%distance>0)then
            if(.not.camera%is_visible(maxval(points(3,first:last:stride))))then
                call draw_projected_path(painter,camera,points(:,first:last:stride))
                return
            end if
        end if
        if(straight_mesh_edge(points,first,last,stride,tolerance))then
            call painter%drawLine(points(1,first),points(2,first),points(1,last),points(2,last))
        else
            call painter%drawPolyline(points(1,first:last:stride),points(2,first:last:stride))
        end if
    end subroutine paint_mesh_stroke

    pure logical function straight_mesh_edge(points,first,last,stride,tolerance) result(straight)
        real(dp), intent(in) :: points(:,:)
        integer, intent(in) :: first,last,stride
        real(dp), intent(in) :: tolerance
        real(dp) :: chord(2),delta(2),length_squared,along,cross,previous,cross_limit
        integer :: node

        straight=.true.
        if(last-first==stride)return
        straight=.false.
        chord=points(:2,last)-points(:2,first)
        length_squared=sum(chord*chord)
        if(.not.ieee_is_finite(length_squared).or.length_squared<0.25_dp)return
        previous=0.0_dp
        cross_limit=tolerance**2*length_squared
        do node=first+stride,last-stride,stride
            delta=points(:2,node)-points(:2,first)
            along=dot_product(chord,delta)
            if(.not.ieee_is_finite(along).or.along<previous.or.along>length_squared)return
            cross=chord(1)*delta(2)-chord(2)*delta(1)
            if(.not.ieee_is_finite(cross).or.cross*cross>cross_limit)return
            previous=along
        end do
        straight=.true.
    end function straight_mesh_edge

    logical function mesh_boundary_face(camera,points,counts,nodes,side,lower,upper,face) result(visible)
        type(camera_t),intent(in) :: camera
        real(dp), intent(in) :: points(:,:)
        integer, intent(in) :: counts(3),nodes(:),side,lower(3),upper(3)
        integer, intent(out) :: face(4)
        integer :: axis,stride(3),corner(3),target,inward,i

        visible=.false.
        face=nodes(mesh_hex_faces(:,side))
        axis=(side+1)/2
        stride=[1,counts(1),product(counts(:2))]
        corner=[(mod((nodes(1)-1)/stride(i),counts(i)),i=1,3)]
        if(any(corner<lower).or.any(corner>=upper))return
        target=lower(axis); inward=nodes(8)
        if(mod(side,2)==0)then
            target=upper(axis)
            inward=nodes(1)
        end if
        if(mod((face(1)-1)/stride(axis),counts(axis))/=target)return
        visible=mesh_face_front(camera,points,face,inward)
    end function mesh_boundary_face

    pure logical function mesh_face_front(camera,points,face,inward) result(visible)
        type(camera_t),intent(in) :: camera
        real(dp),intent(in) :: points(:,:)
        integer,intent(in) :: face(4),inward
        visible=projected_front(points(:,face(1)),points(:,face(2)),points(:,face(4)),points(:,inward),camera)
    end function mesh_face_front

    subroutine paint_mesh_grid(camera,painter,points,counts,lower,upper,kind,wireframe)
        type(camera_t),intent(in) :: camera
        type(QPainter), intent(inout) :: painter
        real(dp), intent(in) :: points(:,:)
        integer, intent(in) :: counts(3),lower(3),upper(3),kind
        logical, intent(in) :: wireframe
        integer :: stride(3),side,normal,along,across,base,i,first,last,span(3),line,lines,far,offset,border
        real(dp) :: spacing,pixel_span
        logical :: front

        ! Each front-facing side keeps the native direction-1-fastest node order.
        stride=[1,counts(1),product(counts(:2))]
        span=upper-lower
        border=merge(1,0,wireframe.and.kind==3)
        do side=merge(5,1,kind==2),merge(5,6,kind==2)
            front=.true.
            if(kind==3)front=volume_face_front(camera,points,counts,side,lower,upper)
            if(.not.front.and..not.wireframe)cycle
            spacing=merge(3.0_dp,5.0_dp,front)
            normal=(side+1)/2
            base=1+sum(lower*stride)
            if(mod(side,2)==0)base=base+span(normal)*stride(normal)
            do along=1,3
                if(along==normal)cycle
                across=6-normal-along
                lines=span(across)
                if(wireframe.and.lines>1)then
                    far=base+span(along)*stride(along)
                    offset=span(across)*stride(across)
                    pixel_span=max(projected_line_span(base,offset,stride(across)), &
                        projected_line_span(far,offset,stride(across)))
                    if(pixel_span<spacing*real(lines,dp))lines=max(1,ceiling(pixel_span/spacing))
                end if
                do line=border,lines-border
                    i=line*span(across)/max(1,lines)
                    first=base+i*stride(across)
                    last=first+span(along)*stride(along)
                    if(wireframe)then
                        call paint_mesh_stroke(camera,painter,points,first,last,stride(along),straight_grid_tolerance)
                    else
                        call draw_projected_path(painter,camera,points(:,first:last:stride(along)))
                    end if
                end do
            end do
        end do
    contains
        real(dp) function projected_line_span(first,offset,step) result(pixels)
            integer,intent(in) :: first,offset,step
            real(dp) :: bounds(2)

            bounds=maxval(points(:2,first:first+offset:step),dim=2)-minval(points(:2,first:first+offset:step),dim=2)
            pixels=norm2(bounds)
        end function projected_line_span
    end subroutine paint_mesh_grid

    subroutine pick_mesh_cell(s,x,y,mesh_id,part,cell,face,view_depth,opaque_only,value)
        real(dp), optional, intent(out) :: value
        real(dp) :: weights(12)
        type(studio_t), intent(in) :: s
        real(dp), intent(in) :: x,y
        integer, intent(out) :: mesh_id,part,cell,face
        real(dp), intent(out), optional :: view_depth
        logical, intent(in), optional :: opaque_only
        type(camera_t) :: camera
        type(projected_mesh_part), allocatable :: parts(:)
        real(dp) :: click(2),distance,depth,best_distance,best_depth,radius,parameter
        integer :: id,p,c,kind,side,vertices(4),i,j,k,base,step(2),extent(2)
        logical :: hit,require_opaque

        mesh_id=0; part=0; cell=0; face=0
        if(present(value))value=0
        if(present(view_depth))view_depth=-huge(1.0_dp)
        if(.not.s%display%meshes)return
        require_opaque=.false.
        if(present(opaque_only))require_opaque=opaque_only
        if(require_opaque.and.(.not.s%mesh_shaded.or.s%viewport_style==viewport_wireframe))return
        if(.not.workspace_view_hit(s,x,y))return
        if(.not.prepare_camera(s,camera))return
        click=[x,y]
        best_distance=huge(1.0_dp)
        best_depth=-huge(1.0_dp)
        call project_visible_meshes(s,camera,.false.,parts,clip=[x-s%options%value(opt_edge),y-s%options%value(opt_edge), &
            x+s%options%value(opt_edge),y+s%options%value(opt_edge)])
        do k=1,size(parts)
            id=parts(k)%mesh
            p=parts(k)%part
            kind=s%document%meshes(id)%kind
            if(require_opaque.and.(kind==1.or.parts(k)%overlay))cycle
            radius=merge(s%options%value(opt_edge),0.0_dp,kind==1)
            associate(points=>parts(k)%points,counts=>parts(k)%counts,lower=>parts(k)%lower,upper=>parts(k)%upper)
                if(camera%distance<=0.or.camera%is_visible(maxval(points(3,:))))then
                    if(any(click<minval(points(:2,:),dim=2)-radius))cycle
                    if(any(click>maxval(points(:2,:),dim=2)+radius))cycle
                end if
                if(allocated(parts(k)%section_faces))then
                    do i=1,size(parts(k)%section_faces)
                        associate(clipped=>parts(k)%section_faces(i))
                            if(.not.clipped%front)cycle
                            call default_raster%projected_face_hit(clipped%points(:,:clipped%count),click, &
                                weights(:clipped%count),depth,hit,camera)
                            if(.not.hit)cycle
                            distance=0.0_dp
                            c=clipped%cell
                            call offer_hit(clipped%side)
                        end associate
                    end do
                    cycle
                end if
                associate(cells=>s%document%meshes(id)%parts(p)%cells)
                    select case(kind)
                    case(1)
                        do c=1,size(cells,1)
                            call nearest_curve_parameter(camera,points(:,cells(c,:)),click,parameter,hit,distance,depth)
                            if(hit.and.distance<=radius**2)call offer_hit(0)
                        end do
                    case(2)
                        do c=1,size(cells,1)
                            vertices=cells(c,mesh_quad_nodes)
                            call default_raster%projected_face_hit(points(:,vertices),click,weights(:4),depth,hit,camera)
                            if(hit)then
                                distance=0.0_dp
                                call offer_hit(0)
                            end if
                        end do
                    case(3)
                        do side=1,6
                            if(btest(parts(k)%hidden_sides,side-1))cycle
                            if(.not.s%mesh_shaded)then
                                if(.not.volume_face_front(camera,points,counts,side,lower,upper))cycle
                            end if
                            call mesh_boundary_cells(counts,lower,upper,side,base,step,extent)
                            do j=0,extent(2)-1
                                do i=0,extent(1)-1
                                    c=base+i*step(1)+j*step(2)
                                    if(require_opaque.and.s%mesh_view==mesh_lattice.and..not.parts(k)%field)then
                                        if(.not.mesh_cell_in_selection(s,id,p,c))cycle
                                    end if
                                    if(.not.mesh_boundary_face(camera,points,counts,cells(c,:),side,lower,upper,vertices))cycle
                                    call default_raster%projected_face_hit(points(:,vertices),click,weights(:4),depth,hit,camera)
                                    if(.not.hit)cycle
                                    distance=0.0_dp
                                    call offer_hit(side)
                                end do
                            end do
                        end do
                    case default
                        cycle
                    end select
                end associate
            end associate
        end do
        if(present(view_depth))view_depth=best_depth
    contains
        subroutine offer_hit(side)
            integer, intent(in) :: side

            if(distance>best_distance)return
            if(distance==best_distance)then
                if(depth<best_depth)return
                if(depth==best_depth.and.mesh_id==s%selected_mesh)return
                if(depth==best_depth.and.id/=s%selected_mesh)return
            end if
            best_distance=distance
            best_depth=depth
            mesh_id=id; part=p; cell=c; face=side
            if (.not.present(value)) return
            value=0
            if (.not.parts(k)%field) return
            associate (data=>s%document%field_view%parts(p)%values)
                if (s%document%field_view%cell) then
                    value=data(c)
                else if (allocated(parts(k)%section_values)) then
                    associate (n=>parts(k)%section_faces(i)%count)
                        value=dot_product(parts(k)%section_values(:n,i),weights(:n))
                    end associate
                else if (kind==1) then
                    associate (nodes=>s%document%meshes(id)%parts(p)%cells(c,:))
                        value=(1-parameter)*data(nodes(1))+parameter*data(nodes(2))
                    end associate
                else
                    value=dot_product(data(vertices),weights(:4))
                end if
            end associate
        end subroutine offer_hit
    end subroutine pick_mesh_cell

    subroutine add_mesh_faces(camera,quads,used,s,part,part_index,selected,canvas,bounds)
        type(camera_t),intent(in) :: camera
        type(screen_quad), intent(inout) :: quads(:)
        integer, intent(inout) :: used
        type(studio_t), intent(in) :: s
        type(projected_mesh_part), intent(in) :: part
        integer, intent(in) :: part_index
        logical, intent(in) :: selected
        integer,intent(in) :: canvas(2)
        integer :: side,cell,vertices(4),i,j,base,step(2),extent(2)
        real(dp),intent(in),optional :: bounds(4)
        real(dp) :: clip(4),eye(3),direction(3)
        logical :: clip_faces

        if(allocated(part%section_faces))return
        clip=[-4.0_dp,-4.0_dp,real(canvas,dp)+4.0_dp]
        associate(mesh=>s%document%meshes(part%mesh),points=>part%points)
            if(present(bounds))then
                clip_faces=any(bounds(:2)<clip(:2)).or.any(bounds(3:)>clip(3:))
            else
                clip_faces=any(minval(points(:2,:),dim=2)<clip(:2)).or.any(maxval(points(:2,:),dim=2)>clip(3:))
            end if
            if(part%exterior)then
                direction=camera%basis(3,:)
                eye=camera%center+camera%distance*direction
                associate(buffer=>s%display_cache%meshes(part%mesh)%parts(part%part))
                    do i=1,size(buffer%faces)
                        associate(face=>buffer%faces(i))
                            if(btest(part%hidden_sides,face%side-1))cycle
                            vertices=face%vertices
                            if(camera%distance>0)direction=eye-mesh%parts(part%part)%points(buffer%nodes(vertices(1)),:)
                            if(dot_product(face%normal,direction)<=0)cycle
                            if(clip_faces)then
                                if(.not.viewport_quad_intersects(camera,points,vertices,clip))cycle
                            end if
                            used=used+1
                            quads(used)=screen_quad(vertices,face%side,0,0.25_dp*sum(points(3,vertices)),selected,part_index,face%cell)
                        end associate
                    end do
                end associate
                return
            end if
            associate(cells=>mesh%parts(part%part)%cells)
                select case(mesh%kind)
                case(2)
                    do cell=1,size(cells,1)
                        vertices=cells(cell,mesh_quad_nodes)
                        if(clip_faces)then
                            if(.not.viewport_quad_intersects(camera,points,vertices,clip))cycle
                        end if
                        used=used+1
                        quads(used)=screen_quad(vertices,0,0,0.25_dp*sum(points(3,vertices)),selected,part_index,cell)
                    end do
                case(3)
                    do side=1,6
                        if(btest(part%hidden_sides,side-1))cycle
                        call mesh_boundary_cells(part%counts,part%lower,part%upper,side,base,step,extent)
                        do j=0,extent(2)-1
                            do i=0,extent(1)-1
                                cell=base+i*step(1)+j*step(2)
                                if(.not.mesh_boundary_face(camera,points,part%counts,cells(cell,:),side, &
                                    part%lower,part%upper,vertices))cycle
                                if(clip_faces)then
                                    if(.not.viewport_quad_intersects(camera,points,vertices,clip))cycle
                                end if
                                used=used+1
                                quads(used)=screen_quad(vertices,side,0,0.25_dp*sum(points(3,vertices)), &
                                    selected,part_index,cell)
                            end do
                        end do
                    end do
                case default
                    return
                end select
            end associate
        end associate
    end subroutine add_mesh_faces

    function mesh_face_color(camera,points,vertices,scale,selected,picked,opacity,source_rgb,options) result(color)
        type(view_options_t),intent(in) :: options
        type(camera_t),intent(in) :: camera
        integer,intent(in) :: source_rgb(3)
        real(dp), intent(in) :: points(:,:),scale
        integer, intent(in) :: vertices(4),opacity
        logical, intent(in) :: selected,picked
        type(QColor) :: color

        color=lit_mesh_color(default_raster%projected_face_light(points,vertices,scale,camera=camera),selected,picked,opacity,.false.,source_rgb,options)
    end function mesh_face_color

    function mesh_section_color(camera,face,scale,selected,picked,opacity,source_rgb,options) result(color)
        type(view_options_t),intent(in) :: options
        type(camera_t),intent(in) :: camera
        integer,intent(in) :: source_rgb(3)
        type(mesh_section_face), intent(in) :: face
        real(dp), intent(in) :: scale
        integer, intent(in) :: opacity
        logical, intent(in) :: selected,picked
        type(QColor) :: color

        color=lit_mesh_color(default_raster%projected_face_light(face%points,[1,2,3,face%count],scale,camera=camera), &
            selected,picked,opacity,face%side==0,source_rgb,options)
    end function mesh_section_color

    function lit_mesh_color(light,selected,picked,opacity,cap,source_rgb,options) result(color)
        type(view_options_t),intent(in) :: options
        integer,intent(in) :: source_rgb(3)
        real(dp), intent(in) :: light
        integer, intent(in) :: opacity
        logical, intent(in) :: selected,picked,cap
        type(QColor) :: color
        integer :: base(3),rgb(3),accent(3)
        real(dp) :: amount

        base=[56,113,128]
        if(source_rgb(1)>=0)base=source_rgb
        if(cap)base=[115,173,175]
        if(picked.or.(selected.and.source_rgb(1)<0.and..not.cap))then
            accent=mesh_selection_rgb(options,merge([186,105,208],[62,141,157],picked))
            amount=options%value(opt_select_alpha)/100
            base=nint((1-amount)*base+amount*accent)
        end if
        rgb=min(255,nint(real(base,dp)*(0.57_dp+0.56_dp*light))+nint(15.0_dp*light))
        color=QColor(rgb(1),rgb(2),rgb(3),opacity)
    end function lit_mesh_color
end module forcad_studio_viewport_mesh
