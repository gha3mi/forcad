module studio_viewport_mesh
    use forcad_camera, only: camera_visible,clip_projected_polygon
    use forcad_utils, only: mesh_quad_nodes=>quad_perimeter,frame_cross
    use, intrinsic :: iso_fortran_env,only: int64
    use studio_display_cache,only: projected_mesh_part,mesh_display_buffer,mesh_display_part,exterior_quad
    use studio_system_memory,only: operation_memory_budget
    use studio_viewport_camera,only: viewport_preview_raster
    use forcad_raster, only: projected_face_hit,projected_face_light
    use forcad, only: coordinate_frame
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
    use qt, only: QBrush, QColor, QPainter, QPen, Qt_DashLine, Qt_NoBrush
    use qt,only: QFont,Qt_AlignCenter
    use studio_scene,only: scene_has_entry
    use studio_presentation_text,only: integer_text
    use studio_viewport_camera,only: clear_fit_bounds
    use studio_edit_history,only: document_undo_stamp
    use studio_selection, only: selection_mesh
    use studio_workspace_selection, only: mesh_in_selection, mesh_cell_in_selection
    use studio_state, only: studio_t, dp, studio_mesh_count, scene_patch_drawn, mesh_exterior, mesh_lattice, mesh_layer, viewport_wireframe
    use studio_mesh, only: studio_mesh_part
    use studio_multipatch_collection, only: multipatch_contains
    use studio_viewport_camera, only: viewport_camera, prepare_camera, workspace_view_hit, mesh_drawable, mesh_volume_limits, &
        rotate_for_view,project_vertex,project_mesh_vertices,project_viewport_box,viewport_clip_intersects,viewport_thread_count
    use studio_viewport_primitives, only: screen_quad, project_points, draw_dot, paint_tensor_lines, volume_face_front, &
        nearest_curve_parameter, preview_transform,draw_projected_path
    use studio_mesh_section, only: mesh_section_face, build_mesh_section, mesh_boundary_cells, mesh_hex_faces,projected_front
    implicit none(type, external)
    private

    public :: projected_mesh_part, project_visible_meshes, mesh_replaces_patch_fill, paint_mesh_layer_guides
    public :: mesh_section_position,prepare_mesh_display
    public :: paint_mesh_sizing_handles,press_mesh_sizing_handle

    type :: sizing_handle
        real(dp) :: anchor(2)=0,center(2)=0,half_width=0
        character(:),allocatable :: text
        logical :: mixed=.false.
    end type
    real(dp),parameter :: step_width=24.0_dp,half_height=13.0_dp
    character(*),parameter :: directions='UVW'
    character(7),parameter :: axis_colors(3)=['#8ce0db','#a2c7fb','#eda9da']
    public :: mesh_covered_patches,mesh_world_points,mesh_overlays_patch,mesh_exposes_interior
    public :: paint_mesh_details, pick_mesh_cell, add_mesh_faces, mesh_face_color, mesh_section_face, mesh_section_color

    real(dp), parameter :: mesh_line_pick_radius=7.0_dp, straight_grid_tolerance=1.0e-8_dp, straight_preview_tolerance=0.6_dp

contains

    subroutine mesh_sizing_handles(s,camera,handles)
        type(studio_t),intent(in) :: s
        type(viewport_camera),intent(in) :: camera
        type(sizing_handle),intent(out) :: handles(3)
        integer :: rank,id,axis,other,n(3),stride(3),first,last,corner,i,j,mid,value
        real(dp) :: bounds(4),p(3),a(3),b(3),offset(2),center(2),position(2),score,best,half(2)
        logical :: overlaps

        if(.not.s%mesh_tool%active.or.s%mesh_pick.or.s%transform_mode>0)return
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
            p=project_vertex(camera,0.5_dp*(patch%world_bounds(:,1)+patch%world_bounds(:,2)))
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
                        a=project_vertex(camera,patch%points(:,first))
                        b=project_vertex(camera,patch%points(:,last))
                        p=project_vertex(camera,patch%points(:,mid))
                        if(mod(n(axis),2)==0)then
                            p=project_vertex(camera,0.5_dp*(patch%points(:,mid)+patch%points(:,mid+stride(axis))))
                        end if
                        if(.not.camera_visible(camera,p(3)))cycle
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
        type(viewport_camera),intent(in) :: camera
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
        type(viewport_camera) :: camera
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

        n=studio_mesh_count(s)
        exterior=s%mesh_shaded.and.s%mesh_view==mesh_exterior.and.s%section%mode==0.and. &
            s%viewport_style/=viewport_wireframe.and..not.viewport_preview_raster(s)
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
        type(exterior_quad) :: quad
        integer(int64) :: required,faces
        integer :: n(3),span(3),side,base,step(2),extent(2),i,j,k,id,cell,inside,nodes(4),status,vertices
        real(dp) :: normal(3),origin(3),orientation

        n=piece%samples
        if(any(n<3).or.size(piece%points,2)/=3)return
        span=n-1
        vertices=size(piece%points,1)-product(n-2)
        faces=2_int64*(int(span(1),int64)*span(2)+int(span(3),int64)*sum(span(:2)))
        required=faces*(storage_size(quad)/8)+ &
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
                    normal=frame_cross(piece%points(nodes(2),:)-origin,piece%points(nodes(4),:)-origin)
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

    subroutine project_visible_meshes(s,camera,moving,parts,clip,display)
        type(studio_t), intent(in) :: s
        type(viewport_camera), intent(in) :: camera
        logical, intent(in) :: moving
        type(projected_mesh_part), allocatable, intent(out) :: parts(:)
        real(dp), intent(in), optional :: clip(4)
        logical,optional,intent(in) :: display
        logical :: cached,exterior
        integer :: id,used,part_count,section_axis,i,part,counts(3),lower(3),upper(3),point,dimensions,y_column
        logical,allocatable :: visible(:)
        integer,allocatable :: targets(:,:)
        real(dp),allocatable :: world(:,:)
        real(dp) :: section_coordinate,section_normal(3),position(3)
        logical :: section_front,transform

        type(coordinate_frame) :: frame

        if(.not.s%display%meshes)then
            allocate(parts(0))
            return
        end if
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
            s%viewport_style/=viewport_wireframe.and..not.viewport_preview_raster(s)
        part_count=0
        allocate(visible(studio_mesh_count(s)))
        do id=1,studio_mesh_count(s)
            visible(id)=mesh_drawable(s,id)
            if(visible(id))part_count=part_count+size(s%document%meshes(id)%parts)
        end do
        allocate(targets(2,part_count))
        used=0
        do id=1,studio_mesh_count(s)
            if(id/=s%selected_mesh)call collect_parts(id)
        end do
        if(s%selected_mesh>0)call collect_parts(s%selected_mesh)
        if(present(clip).and..not.moving)then
            !$omp parallel do default(none) schedule(static) if(used>=256) num_threads(viewport_thread_count(used,64)) &
            !$omp shared(s,camera,clip,targets,used,cached) private(id,part)
            do i=1,used
                id=targets(1,i)
                part=targets(2,i)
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
        !$omp shared(s,frame,camera,moving,used,targets,parts,section_axis,section_coordinate,section_front,exterior) &
        !$omp private(id,part,counts,lower,upper,world,transform,dimensions,y_column,point,position)
        do i=1,used
            id=targets(1,i)
            part=targets(2,i)
            associate(mesh=>s%document%meshes(id),piece=>s%document%meshes(id)%parts(part),projected=>parts(i))
                counts=piece%samples
                call mesh_volume_limits(s,counts,lower,upper)
                projected%mesh=id
                projected%part=part
                projected%overlay=mesh_overlays_patch(s,mesh%kind,piece%variant)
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
                    world=mesh_world_points(s,piece,transform)
                    call project_points(s,camera,projected%points,world)
                    call build_mesh_section(world,projected%points,piece%cells,counts,lower,upper, &
                        frame,section_coordinate,s%section%positive,section_front,projected%section_faces,camera)
                else
                    dimensions=size(piece%points,2)
                    y_column=min(dimensions,2)
                    if(exterior.and..not.transform.and.mesh%kind==3)then
                        associate(buffer=>s%display_cache%meshes(id)%parts(part))
                            if(allocated(buffer%nodes))then
                                projected%exterior=.true.
                                allocate(projected%points(3,size(buffer%nodes)))
                                do point=1,size(buffer%nodes)
                                    position=real(piece%points(buffer%nodes(point),:),dp)
                                    projected%points(:,point)=project_vertex(camera,position)
                                end do
                                cycle
                            end if
                        end associate
                    end if
                    allocate(projected%points(3,size(piece%points,1)))
                    if(dimensions==3.and..not.transform)then
                        call project_mesh_vertices(camera,piece%points,projected%points)
                        cycle
                    end if
                    do point=1,size(piece%points,1)
                        position=[real(piece%points(point,1),dp), &
                            merge(real(piece%points(point,y_column),dp),0.0_dp,dimensions>=2), &
                            merge(real(piece%points(point,dimensions),dp),0.0_dp,dimensions==3)]
                        if(transform)position=preview_transform(s%transform_drag,position)
                        projected%points(:,point)=project_vertex(camera,position)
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
                do index=1,size(mesh%parts)
                    used=used+1
                    targets(:,used)=[mesh_id,index]
                end do
            end associate
        end subroutine collect_parts
    end subroutine project_visible_meshes

    logical function mesh_part_intersects(camera,part,clip) result(intersects)
        type(viewport_camera), intent(in) :: camera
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
        type(coordinate_frame),intent(out) :: frame
        type(studio_t), intent(in) :: s
        integer, intent(out) :: axis
        real(dp), intent(out) :: coordinate
        real(dp) :: lower,upper,fraction
        integer :: mesh,part,direction,node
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
        do mesh=1,studio_mesh_count(s)
            if(.not.mesh_drawable(s,mesh))cycle
            if(s%document%meshes(mesh)%kind/=3)cycle
            do part=1,size(s%document%meshes(mesh)%parts)
                associate(points=>s%document%meshes(mesh)%parts(part)%points)
                    if(size(points,2)/=3)cycle
                    if(direction<=3.and.s%document%frames%active==0)then
                        lower=min(lower,real(minval(points(:,direction)),dp))
                        upper=max(upper,real(maxval(points(:,direction)),dp))
                    else
                        do node=1,size(points,1)
                            height=frame%plane_distance(points(node,:))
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
        if(.not.mesh_exposes_interior(s,kind))return
        do id=1,studio_mesh_count(s)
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
        if(.not.mesh_exposes_interior(s,3))return
        do id=1,studio_mesh_count(s)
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

    function mesh_world_points(s,part,transform) result(world)
        type(studio_t), intent(in) :: s
        type(studio_mesh_part), intent(in) :: part
        logical, intent(in) :: transform
        real(dp), allocatable :: world(:,:)
        integer :: point

        allocate(world(3,size(part%points,1)),source=0.0_dp)
        world(:size(part%points,2),:)=transpose(real(part%points,dp))
        if(transform)then
            do point=1,size(world,2)
                world(:,point)=preview_transform(s%transform_drag,world(:,point))
            end do
        end if
    end function mesh_world_points

    subroutine paint_mesh_layer_guides(camera,painter,s,parts,navigating)
        type(viewport_camera),intent(in) :: camera
        type(QPainter), intent(inout) :: painter
        type(studio_t), intent(in) :: s
        type(projected_mesh_part), intent(in) :: parts(:)
        logical, optional, intent(in) :: navigating
        integer :: i

        if(size(parts)==0.or.s%section%mode/=0)return
        if(present(navigating))then
            if(navigating)return
        end if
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

    subroutine paint_mesh_details(camera,painter,s,parts,navigating,source_selected)
        type(viewport_camera),intent(in) :: camera
        type(QPainter), intent(inout) :: painter
        type(studio_t), intent(in) :: s
        type(projected_mesh_part), intent(in) :: parts(:)
        logical, optional, intent(in) :: navigating
        logical, optional, intent(in) :: source_selected(:,:)
        type(QPen) :: wire,marker,shared_edge
        integer :: i,node,kind,alpha,cell,j,mesh_id,variant
        logical :: selected,wireframe,preview,new_mesh,source_marked,cyan

        wireframe=s%viewport_style==viewport_wireframe
        preview=.false.
        if(present(navigating))preview=navigating
        selected=.false.
        alpha=190
        mesh_id=0
        cyan=.false.
        call painter%save()
        do i=1,size(parts)
            associate(part=>parts(i),mesh=>s%document%meshes(parts(i)%mesh))
                if(allocated(part%section_faces))cycle
                kind=mesh%kind
                new_mesh=part%mesh/=mesh_id
                if(new_mesh)then
                    mesh_id=part%mesh
                    selected=mesh_in_selection(s,mesh_id)
                    alpha=merge(245,190,selected)
                    wire=QPen(QColor(255,213,139,alpha),merge(1.5_dp,1.0_dp,selected))
                    shared_edge=QPen(QColor(255,213,139,alpha+(alpha*(255-alpha)+127)/255),wire%width)
                end if
                if(preview)then
                    source_marked=.false.
                    if(present(source_selected))then
                        variant=mesh%parts(part%part)%variant
                        if(variant>=1.and.variant<=size(source_selected,1).and.kind>=1.and.kind<=size(source_selected,2))then
                            source_marked=source_selected(variant,kind)
                        end if
                    end if
                    if(new_mesh.or.(source_marked.neqv.cyan))then
                        cyan=source_marked
                        if(cyan)then
                            call painter%setPen(QPen(QColor(130,235,255,215),0.0_dp))
                        else
                            call painter%setPen(QPen(QColor(255,213,139,alpha),0.0_dp))
                        end if
                    end if
                end if
                associate(points=>part%points,counts=>part%counts,lower=>part%lower,upper=>part%upper)
                    if(kind==3.and.s%mesh_view==mesh_lattice.and..not.preview)then
                        call painter%setPen(QPen(QColor(228,168,92,merge(103,70,selected)),0.8_dp))
                        call paint_tensor_lines(painter,points,counts,[.true.,.true.,.true.], &
                            maxval(counts),boundary_only=.false.,camera=camera)
                    end if
                    if(s%mesh_shaded.and.kind>1.and..not.wireframe)cycle
                    if(preview)then
                        if(kind==3)then
                            call paint_mesh_perimeter(camera,painter,points,counts,lower,upper,kind,straight_preview_tolerance)
                        else
                            call paint_mesh_perimeter(camera,painter,points,counts,[0,0,0],counts-1,kind,straight_preview_tolerance)
                        end if
                    else
                        if(wireframe.and.kind==3)then
                            call painter%setPen(shared_edge)
                            call paint_mesh_perimeter(camera,painter,points,counts,lower,upper,kind,straight_grid_tolerance)
                            call painter%setPen(wire)
                        else if(new_mesh.or.kind==1.or.s%mesh_view==mesh_lattice)then
                            call painter%setPen(wire)
                        end if
                        select case(kind)
                        case(1)
                            call draw_projected_path(painter,camera,points)
                            marker=QPen(QColor(255,231,181,alpha),1.3_dp)
                            call painter%setPen(marker)
                            call painter%setBrush(QColor('#172732'))
                            do node=1,size(points,2)
                                if(.not.camera_visible(camera,points(3,node)))cycle
                                call draw_dot(painter,points(:2,node),merge(3.2_dp,2.7_dp,selected))
                            end do
                        case(2)
                            call paint_mesh_grid(camera,painter,points,counts,[0,0,0],counts-1,kind,wireframe)
                        case(3)
                            call paint_mesh_grid(camera,painter,points,counts,lower,upper,kind,wireframe)
                        case default
                            cycle
                        end select
                    end if
                    if(all(s%canvas_gesture%viewport_mesh_hover(:2)==[part%mesh,part%part]))then
                        cell=s%canvas_gesture%viewport_mesh_hover(3)
                        if(cell>=1.and.cell<=size(mesh%parts(part%part)%cells,1))then
                            call paint_mesh_cell(camera,painter,points,counts,mesh%parts(part%part)%cells(cell,:), &
                                kind,lower,upper,wireframe,hovered=.true.)
                        end if
                    end if
                    if(.not.selected)cycle
                    if(allocated(s%selection%items))then
                        do j=1,s%selection%count()
                            associate(target=>s%selection%items(j))
                                if(target%category/=selection_mesh.or.target%id/=part%mesh.or.target%part/=part%part)cycle
                                cell=target%item
                                if(cell<1.or.cell>size(mesh%parts(part%part)%cells,1))cycle
                                call paint_mesh_cell(camera,painter,points,counts,mesh%parts(part%part)%cells(cell,:), &
                                    kind,lower,upper,wireframe)
                            end associate
                        end do
                    else if(part%part==s%mesh_cell(1))then
                        cell=s%mesh_cell(2)
                        if(cell<1.or.cell>size(mesh%parts(part%part)%cells,1))cycle
                        call paint_mesh_cell(camera,painter,points,counts,mesh%parts(part%part)%cells(cell,:),kind,lower,upper,wireframe)
                    end if
                end associate
            end associate
        end do
        call painter%restore()
    end subroutine paint_mesh_details

    subroutine paint_mesh_cell(camera,painter,points,counts,nodes,kind,lower,upper,wireframe,hovered)
        type(viewport_camera),intent(in) :: camera
        type(QPainter), intent(inout) :: painter
        real(dp), intent(in) :: points(:,:)
        integer, intent(in) :: counts(3),nodes(:),kind,lower(3),upper(3)
        logical, intent(in) :: wireframe
        logical, optional, intent(in) :: hovered
        integer :: side,face(4)
        logical :: hover
        type(QColor) :: outline

        hover=.false.
        if(present(hovered))hover=hovered
        outline=QColor('#fde2fc')
        if(hover)outline=QColor('#c4e6f4')
        call painter%save()
        call painter%setPen(QPen(outline,merge(1.5_dp,2.5_dp,hover)))
        if(wireframe.or.hover)then
            call painter%setBrush(QBrush(style=Qt_NoBrush))
        else
            call painter%setBrush(QColor(204,98,222,164))
        end if
        select case(kind)
        case(1)
            if(.not.hover)then
                call painter%setPen(QPen(QColor(146,77,187,238),7.0_dp))
                call draw_projected_path(painter,camera,points(:,nodes(:2)))
                call painter%setPen(QPen(outline,3.0_dp))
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
                call clip_projected_polygon(camera,points(:,face),polygon,count)
                if(count>=3)call painter%drawPolygon(polygon(1,:count),polygon(2,:count))
            else
                call painter%drawPolygon(points(1,face),points(2,face))
            end if
        end subroutine
    end subroutine paint_mesh_cell

    subroutine paint_mesh_perimeter(camera,painter,points,counts,lower,upper,kind,tolerance)
        type(viewport_camera),intent(in) :: camera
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
        type(viewport_camera),intent(in) :: camera
        type(QPainter), intent(inout) :: painter
        real(dp), intent(in) :: points(:,:),tolerance
        integer, intent(in) :: first,last,stride

        if(camera%distance>0)then
            if(.not.camera_visible(camera,maxval(points(3,first:last:stride))))then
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
        type(viewport_camera),intent(in) :: camera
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
        type(viewport_camera),intent(in) :: camera
        real(dp),intent(in) :: points(:,:)
        integer,intent(in) :: face(4),inward
        visible=projected_front(points(:,face(1)),points(:,face(2)),points(:,face(4)),points(:,inward),camera)
    end function mesh_face_front

    subroutine paint_mesh_grid(camera,painter,points,counts,lower,upper,kind,wireframe)
        type(viewport_camera),intent(in) :: camera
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

    subroutine pick_mesh_cell(s,x,y,mesh_id,part,cell,face,view_depth,opaque_only)
        type(studio_t), intent(in) :: s
        real(dp), intent(in) :: x,y
        integer, intent(out) :: mesh_id,part,cell,face
        real(dp), intent(out), optional :: view_depth
        logical, intent(in), optional :: opaque_only
        type(viewport_camera) :: camera
        type(projected_mesh_part), allocatable :: parts(:)
        real(dp) :: click(2),distance,depth,best_distance,best_depth,radius,parameter
        integer :: id,p,c,kind,side,vertices(4),i,j,k,base,step(2),extent(2)
        logical :: hit,require_opaque

        mesh_id=0; part=0; cell=0; face=0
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
        call project_visible_meshes(s,camera,.false.,parts,clip=[x-mesh_line_pick_radius,y-mesh_line_pick_radius, &
            x+mesh_line_pick_radius,y+mesh_line_pick_radius])
        do k=1,size(parts)
            id=parts(k)%mesh
            p=parts(k)%part
            kind=s%document%meshes(id)%kind
            if(require_opaque.and.(kind==1.or.parts(k)%overlay))cycle
            radius=merge(mesh_line_pick_radius,0.0_dp,kind==1)
            associate(points=>parts(k)%points,counts=>parts(k)%counts,lower=>parts(k)%lower,upper=>parts(k)%upper)
                if(camera%distance<=0.or.camera_visible(camera,maxval(points(3,:))))then
                    if(any(click<minval(points(:2,:),dim=2)-radius))cycle
                    if(any(click>maxval(points(:2,:),dim=2)+radius))cycle
                end if
                if(allocated(parts(k)%section_faces))then
                    do i=1,size(parts(k)%section_faces)
                        associate(clipped=>parts(k)%section_faces(i))
                            if(.not.clipped%front)cycle
                            if(.not.mesh_face_hit(camera,clipped%points(:,:clipped%count),click,depth))cycle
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
                            if(mesh_face_hit(camera,points(:,vertices),click,depth))then
                                distance=0.0_dp
                                call offer_hit(0)
                            end if
                        end do
                    case(3)
                        do side=1,6
                            if(.not.s%mesh_shaded)then
                                if(.not.volume_face_front(camera,points,counts,side,lower,upper))cycle
                            end if
                            call mesh_boundary_cells(counts,lower,upper,side,base,step,extent)
                            do j=0,extent(2)-1
                                do i=0,extent(1)-1
                                    c=base+i*step(1)+j*step(2)
                                    if(require_opaque.and.s%mesh_view==mesh_lattice)then
                                        if(.not.mesh_cell_in_selection(s,id,p,c))cycle
                                    end if
                                    if(.not.mesh_boundary_face(camera,points,counts,cells(c,:),side,lower,upper,vertices))cycle
                                    if(.not.mesh_face_hit(camera,points(:,vertices),click,depth))cycle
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
        end subroutine offer_hit
    end subroutine pick_mesh_cell

    logical function mesh_face_hit(camera,vertices,click,depth) result(hit)
        type(viewport_camera),intent(in) :: camera
        real(dp), intent(in) :: vertices(:,:),click(2)
        real(dp), intent(out) :: depth
        real(dp) :: weights(size(vertices,2))

        call projected_face_hit(vertices,click,weights,depth,hit,camera=camera)
    end function mesh_face_hit

    subroutine add_mesh_faces(camera,quads,used,s,part,part_index,selected,preview,spacing,canvas,bounds)
        type(viewport_camera),intent(in) :: camera
        type(screen_quad), intent(inout) :: quads(:)
        integer, intent(inout) :: used
        type(studio_t), intent(in) :: s
        type(projected_mesh_part), intent(in) :: part
        integer, intent(in) :: part_index
        logical, intent(in) :: selected,preview
        real(dp), intent(in) :: spacing
        integer,intent(in) :: canvas(2)
        integer :: side,cell,vertices(4),i,j,base,step(2),extent(2)
        integer :: jump(3)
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
                            vertices=face%vertices
                            if(camera%distance>0)direction=eye-mesh%parts(part%part)%points(buffer%nodes(vertices(1)),:)
                            if(dot_product(face%normal,direction)<=0)cycle
                            if(clip_faces)then
                                if(.not.mesh_quad_on_screen(camera,points,vertices,clip))cycle
                            end if
                            used=used+1
                            quads(used)=screen_quad(vertices,face%side,0,0.25_dp*sum(points(3,vertices)),selected,part_index,face%cell)
                        end associate
                    end do
                end associate
                return
            end if
            if(preview.and.mesh%kind>=2)then
                jump=mesh_overview_stride(part,spacing)
                if(any(jump>1))then
                    call append_mesh_overview(camera,quads,used,part,part_index,mesh%kind,selected,jump,clip,clip_faces)
                    return
                end if
            end if
            associate(cells=>mesh%parts(part%part)%cells)
                select case(mesh%kind)
                case(2)
                    do cell=1,size(cells,1)
                        vertices=cells(cell,mesh_quad_nodes)
                        if(clip_faces)then
                            if(.not.mesh_quad_on_screen(camera,points,vertices,clip))cycle
                        end if
                        used=used+1
                        quads(used)=screen_quad(vertices,0,0,0.25_dp*sum(points(3,vertices)),selected,part_index,cell)
                    end do
                case(3)
                    do side=1,6
                        call mesh_boundary_cells(part%counts,part%lower,part%upper,side,base,step,extent)
                        do j=0,extent(2)-1
                            do i=0,extent(1)-1
                                cell=base+i*step(1)+j*step(2)
                                if(.not.mesh_boundary_face(camera,points,part%counts,cells(cell,:),side, &
                                    part%lower,part%upper,vertices))cycle
                                if(clip_faces)then
                                    if(.not.mesh_quad_on_screen(camera,points,vertices,clip))cycle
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

    pure logical function mesh_quad_on_screen(camera,points,face,clip) result(visible)
        type(viewport_camera),intent(in) :: camera
        real(dp),intent(in) :: points(:,:),clip(4)
        integer,intent(in) :: face(4)

        if(camera%distance>0)then
            if(.not.camera_visible(camera,maxval(points(3,face))))then
                visible=camera_visible(camera,minval(points(3,face)))
                return
            end if
        end if
        visible=maxval(points(1,face))>=clip(1).and.minval(points(1,face))<=clip(3).and. &
            maxval(points(2,face))>=clip(2).and.minval(points(2,face))<=clip(4)
    end function mesh_quad_on_screen

    function mesh_overview_stride(part,spacing) result(jump)
        type(projected_mesh_part),intent(in) :: part
        real(dp),intent(in) :: spacing
        integer :: jump(3),span(3),stride(3),from,to,base,budget,axis
        real(dp) :: screen_span,tolerance

        jump=1
        span=part%upper-part%lower
        screen_span=maxval(maxval(part%points(:2,:),dim=2)-minval(part%points(:2,:),dim=2))
        if(.not.ieee_is_finite(screen_span).or.screen_span>=spacing*maxval(span))return
        budget=max(1,ceiling(screen_span/spacing))
        jump=max(1,1+(span-1)/budget)
        stride=[1,part%counts(1),product(part%counts(:2))]
        base=1+sum((part%lower+span/2)*stride)
        do axis=1,3
            if(jump(axis)==1)cycle
            from=base-span(axis)/2*stride(axis)
            to=from+span(axis)*stride(axis)
            tolerance=32.0_dp*epsilon(1.0_dp)*max(1.0_dp,maxval(abs(part%points(:,from))),maxval(abs(part%points(:,to))))
            if(norm2(part%points(:,from)-part%points(:,to))<=tolerance)jump(axis)=min(jump(axis),max(1,span(axis)/4))
        end do
    end function mesh_overview_stride

    subroutine append_mesh_overview(camera,quads,used,part,part_index,kind,selected,jump,clip,clip_faces)
        type(viewport_camera),intent(in) :: camera
        type(screen_quad),intent(inout) :: quads(:)
        integer,intent(inout) :: used
        type(projected_mesh_part),intent(in) :: part
        integer,intent(in) :: part_index,kind,jump(3)
        logical,intent(in) :: selected,clip_faces
        real(dp),intent(in) :: clip(4)
        integer :: side,first,axis,along,across,span(3),stride(3),base,inward,i,j,start,a,b,face(4)

        stride=[1,part%counts(1),product(part%counts(:2))]
        span=part%upper-part%lower
        first=merge(1,5,kind==3)
        do side=first,merge(6,5,kind==3)
            axis=(side+1)/2
            along=mod(axis,3)+1
            across=mod(axis+1,3)+1
            base=1+sum(part%lower*stride)
            inward=stride(axis)
            if(mod(side,2)==0)then
                base=base+span(axis)*stride(axis)
                inward=-inward
            end if
            do j=0,span(across)-1,jump(across)
                b=min(jump(across),span(across)-j)*stride(across)
                do i=0,span(along)-1,jump(along)
                    a=min(jump(along),span(along)-i)*stride(along)
                    start=base+i*stride(along)+j*stride(across)
                    face=start+[0,a,a+b,b]
                    if(clip_faces)then
                        if(.not.mesh_quad_on_screen(camera,part%points,face,clip))cycle
                    end if
                    if(kind==3)then
                        if(.not.mesh_face_front(camera,part%points,face,start+inward))cycle
                    end if
                    used=used+1
                    quads(used)=screen_quad(face,side,0,0.25_dp*sum(part%points(3,face)),selected,part_index,0)
                end do
            end do
        end do
    end subroutine append_mesh_overview

    function mesh_face_color(camera,points,vertices,scale,selected,picked,opacity,source_rgb) result(color)
        type(viewport_camera),intent(in) :: camera
        integer,intent(in) :: source_rgb(3)
        real(dp), intent(in) :: points(:,:),scale
        integer, intent(in) :: vertices(4),opacity
        logical, intent(in) :: selected,picked
        type(QColor) :: color

        color=lit_mesh_color(projected_face_light(points,vertices,scale,camera=camera),selected,picked,opacity,.false.,source_rgb)
    end function mesh_face_color

    function mesh_section_color(camera,face,scale,selected,picked,opacity,source_rgb) result(color)
        type(viewport_camera),intent(in) :: camera
        integer,intent(in) :: source_rgb(3)
        type(mesh_section_face), intent(in) :: face
        real(dp), intent(in) :: scale
        integer, intent(in) :: opacity
        logical, intent(in) :: selected,picked
        type(QColor) :: color

        color=lit_mesh_color(projected_face_light(face%points,[1,2,3,face%count],scale,camera=camera),selected,picked,opacity,face%side==0,source_rgb)
    end function mesh_section_color

    function lit_mesh_color(light,selected,picked,opacity,cap,source_rgb) result(color)
        integer,intent(in) :: source_rgb(3)
        real(dp), intent(in) :: light
        integer, intent(in) :: opacity
        logical, intent(in) :: selected,picked,cap
        type(QColor) :: color
        integer :: base(3),rgb(3)

        base=[56,113,128]
        if(selected)base=[62,141,157]
        if(source_rgb(1)>=0)base=source_rgb
        if(cap)base=[115,173,175]
        if(picked)base=[186,105,208]
        rgb=min(255,nint(real(base,dp)*(0.57_dp+0.56_dp*light))+nint(15.0_dp*light))
        color=QColor(rgb(1),rgb(2),rgb(3),opacity)
    end function lit_mesh_color
end module studio_viewport_mesh
