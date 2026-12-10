module studio_viewport_geometry
    use, intrinsic :: iso_fortran_env, only: int8
    use qt, only: QColor,QPainter,QPen,Qt_NoPen
    use studio_state, only: studio_t,dp,mesh_lattice,viewport_wireframe,scene_patch_drawn,studio_mesh_count
    use studio_workspace_selection, only: mesh_in_selection
    use studio_selection, only: selection_mesh,patch_edge_boundaries
    use studio_viewport_camera, only: viewport_camera,viewport_multisampling,viewport_raster_step,viewport_preview_raster, &
        viewport_navigation_active,viewport_thread_count
    use studio_viewport_primitives, only: screen_quad,draw_dot,tabulate_shared_grid_edge_counts
    use studio_viewport_scene, only: projected_patch,corner_sample,edge_total,projected_edge,projected_face_axes, &
        pick_face,pick_edge,pick_vertex
    use studio_viewport_mesh, only: projected_mesh_part,mesh_covered_patches,add_mesh_faces,mesh_face_color,mesh_section_color
    use studio_viewport_depth, only: viewport_depth_t
    implicit none(type,external)
    private
    public :: paint_viewport_geometry

    integer,parameter :: first_triangle(3)=[1,2,3],second_triangle(3)=[1,3,4]
    real(dp),parameter :: edge_ink(3)=[47.0_dp,66.0_dp,80.0_dp],selection_ink(3)=[130.0_dp,235.0_dp,255.0_dp]
    real(dp),parameter :: hover_ink(3)=[196.0_dp,230.0_dp,244.0_dp]
    real(dp),parameter :: mesh_ink(3)=[205.0_dp,164.0_dp,103.0_dp]
    integer,parameter :: shared_mesh_opacity(*)=[180,233,249,253]
    integer,parameter :: dense_preview_patches=1024
    integer,parameter :: parallel_face_count=256,parallel_pixel_count=150000
    ! Extra frame-local scratch only; exceeding the budget keeps the original band path.
    integer,parameter :: shared_edge_table_bytes=8*1024*1024

    type :: face_batch
        integer :: first,last
        real(dp) :: ymin,ymax
    end type face_batch

    type :: face_colors
        real(dp),allocatable :: rgb(:,:)
    end type face_colors

    type :: mesh_cell_selection
        logical,allocatable :: selected(:)
    end type mesh_cell_selection

    type :: shared_mesh_edge_table
        integer(int8),allocatable :: uses(:,:)
    end type shared_mesh_edge_table

contains

    pure subroutine mark_unmeshed_patches(objects,coverage,draw)
        type(projected_patch),intent(in) :: objects(:)
        logical,intent(in) :: coverage(:,:)
        logical,intent(out) :: draw(:)
        integer :: i,id

        draw=.true.
        do i=1,size(objects)
            id=objects(i)%variant
            if(id>=1.and.id<=size(coverage,1))draw(i)=.not.coverage(id,objects(i)%kind)
        end do
    end subroutine mark_unmeshed_patches

    subroutine paint_viewport_geometry(painter,s,camera,objects,parts,width,height,mesh_coverage,navigating)
        type(QPainter),intent(inout) :: painter
        type(studio_t),intent(in) :: s
        type(viewport_camera),intent(in) :: camera
        type(projected_patch),intent(in) :: objects(:)
        type(projected_mesh_part),intent(in) :: parts(:)
        integer,intent(in) :: width,height
        logical,intent(in),optional :: mesh_coverage(:,:)
        logical,intent(in),optional :: navigating
        type(viewport_depth_t) :: buffer
        type(screen_quad),allocatable :: quads(:)
        type(face_colors),allocatable :: shading(:,:)
        type(mesh_cell_selection) :: selection(size(parts))
        type(shared_mesh_edge_table),allocatable :: shared_edges(:)
        integer,allocatable :: smooth_edges(:),transparent(:)
        type(face_batch),allocatable :: batches(:)
        integer,allocatable :: mesh_batch(:)
        integer :: batch_count,raster_height,first_mesh_quad,group
        integer :: capacity,used,transparent_count,object,part,side,primitive,counts(3),lower(2),upper(2),pixel_step
        integer :: transparent_index, threads, bands, band, band_height
        real(dp) :: bias,mesh_spacing,patch_y(2,size(objects))
        logical :: cad_fill(size(objects)),wireframe,overview,light,motion,translucent_faces
        logical,allocatable :: selected_mesh(:)
        logical,allocatable :: coverage(:,:)

        if(size(objects)+size(parts)==0)return
        motion=.false.
        if(present(navigating))motion=navigating
        if(present(mesh_coverage))then
            call mark_unmeshed_patches(objects,mesh_coverage,cad_fill)
        else
            call mesh_covered_patches(s,coverage)
            call mark_unmeshed_patches(objects,coverage,cad_fill)
        end if
        wireframe=s%viewport_style==viewport_wireframe
        if(wireframe)then
            call painter%save()
            do object=1,size(objects)
                associate(patch=>objects(object))
                    if(s%mesh_section_axis>0.and.patch%kind==3.and..not.cad_fill(object))cycle
                    call draw_patch_lines(s,patch,0.0_dp,camera%scale,0,painter=painter)
                end associate
            end do
            do part=1,size(parts)
                if(.not.allocated(parts(part)%section_faces))cycle
                if(size(parts(part)%section_faces)==0)cycle
                call index_mesh_cell_selection(s,parts,selection)
                call draw_sections(.true.)
                exit
            end do
            call painter%restore()
            return
        end if
        call index_mesh_cell_selection(s,parts,selection)
        call viewport_geometry_bounds(objects,parts,[width,height],lower,upper,patch_y)
        if(any(lower>=upper))return
        light=viewport_preview_raster(s).or.motion
        mesh_spacing=merge(9.0_dp,4.0_dp,motion)
        if(any(objects%kind==2))call index_smooth_joins(s,smooth_edges)
        capacity=0
        allocate(shading(6,size(objects)))
        do object=1,size(objects)
            associate(patch=>objects(object))
                if(.not.cad_fill(object).or.patch%kind==1)cycle
                if(patch%selected.and..not.s%layers(1))cycle
                if(patch%kind==2)then
                    capacity=capacity+product(patch%counts(:2)-1)
                else
                    counts=patch%boundary_counts-1
                    capacity=capacity+2*(counts(1)*counts(2)+(counts(1)+counts(2))*counts(3))
                end if
            end associate
        end do
        if(s%mesh_shaded)then
            do part=1,size(parts)
                if(allocated(parts(part)%section_faces))cycle
                counts=parts(part)%upper-parts(part)%lower
                select case(s%document%meshes(parts(part)%mesh)%kind)
                case(2); capacity=capacity+counts(1)*counts(2)
                case(3); capacity=capacity+2*(counts(1)*counts(2)+(counts(1)+counts(2))*counts(3))
                case default
                    cycle
                end select
            end do
        end if
        allocate(quads(capacity),batches(6*count(cad_fill.and.objects%kind==3)+count(cad_fill.and.objects%kind==2)+size(parts)))
        batch_count=0
        used=0
        do object=1,size(objects)
            associate(patch=>objects(object))
                if(.not.cad_fill(object).or.patch%kind==1)cycle
                if(patch%selected.and..not.s%layers(1))cycle
                if(patch%kind==2)then
                    call stage_face(patch%points,patch,1,object)
                else
                    do side=1,6
                        call stage_face(patch%boundary(side)%points,patch,side,object)
                    end do
                end if
            end associate
        end do
        threads=viewport_thread_count()
        !$omp parallel do if(threads>1.and.capacity>=parallel_face_count.and..not.light) num_threads(threads) &
        !$omp schedule(guided) default(none) shared(batch_count)
        do group=1,batch_count
            call shade_batch(group)
        end do
        !$omp end parallel do
        if(s%mesh_shaded)then
            allocate(selected_mesh(studio_mesh_count(s)))
            allocate(mesh_batch(size(parts)),source=0)
            do part=1,size(selected_mesh)
                selected_mesh(part)=.not.s%presenting.and.mesh_in_selection(s,part)
            end do
            do part=1,size(parts)
                associate(piece=>parts(part))
                    overview=light.and.(motion.or.s%mesh_view/=mesh_lattice).and. &
                        .not.allocated(selection(part)%selected).and. &
                        .not.all(s%canvas_gesture%viewport_mesh_hover(:2)==[piece%mesh,piece%part])
                    first_mesh_quad=used+1
                    call add_mesh_faces(quads,used,s,piece,part,selected_mesh(piece%mesh),overview,mesh_spacing,[width,height])
                    if(used>=first_mesh_quad)then
                        call add_batch(first_mesh_quad,piece%points)
                        mesh_batch(part)=batch_count
                    end if
                end associate
            end do
        end if

        pixel_step=viewport_raster_step(s,upper-lower)
        if(pixel_step==1.and.s%interactive_quality.and..not.motion.and.viewport_navigation_active(s))then
            if(count(cad_fill.and.objects%kind>1)>=dense_preview_patches)pixel_step=2
        end if
        if(motion)pixel_step=max(2,pixel_step)
        call buffer%initialize(upper(1)-lower(1),upper(2)-lower(2),lower(1),lower(2), &
            multisample=viewport_multisampling(s).and..not.motion,pixel_step=pixel_step)
        if(.not.buffer%ready())return
        bias=0.85_dp/camera%scale
        translucent_faces=any(objects%opacity<255).or.(size(parts)>0.and.s%mesh_view==mesh_lattice)
        bands=0
        if(threads>1.and.used>=parallel_face_count.and. &
            product(real(upper-lower,dp))>=parallel_pixel_count)then
            call buffer%cover_full_frame()
            raster_height=1+(upper(2)-lower(2)-1)/pixel_step
            band_height=(raster_height+2*threads-1)/(2*threads)
            bands=(raster_height+band_height-1)/band_height
            !$omp parallel do default(none) schedule(dynamic,1) num_threads(threads) shared(bands,band_height)
            do band=1,bands
                call paint_opaque_faces([(band-1)*band_height+1,band*band_height])
            end do
            !$omp end parallel do
        else
            call paint_opaque_faces()
        end if
        if(s%mesh_shaded)call draw_sections(.false.)
        do object=1,size(objects)
            if(cad_fill(object).and.objects(object)%kind==1)then
                call draw_patch_lines(s,objects(object),0.0_dp,camera%scale,0,buffer)
            end if
        end do
        if(translucent_faces)then
            transparent_count=count([(quad_opacity(quads(primitive))<255,primitive=1,used)])
            allocate(transparent(transparent_count))
            transparent_index=0
            do primitive=1,used
                if(quad_opacity(quads(primitive))>=255)cycle
                transparent_index=transparent_index+1
                transparent(transparent_index)=primitive
            end do
            if(transparent_count>0)call sort_quad_indices(quads,transparent,1,transparent_count)
            do transparent_index=1,transparent_count
                primitive=transparent(transparent_index)
                call paint_quad_fill(quads(primitive),quad_opacity(quads(primitive)))
            end do
        end if
        if(allocated(mesh_batch))then
            if(bands>1.and..not.motion)then
                if(.not.light)call stage_shared_mesh_edges()
                !$omp parallel do default(none) schedule(dynamic,1) num_threads(threads) shared(bands,band_height)
                do band=1,bands
                    call paint_mesh_edge_band([(band-1)*band_height+1,band*band_height])
                end do
                !$omp end parallel do
            else
                call paint_mesh_edge_band()
            end if
        end if
        call draw_sections(.true.)
        if(bands>1.and..not.light)then
            !$omp parallel do default(none) schedule(dynamic,1) num_threads(threads) shared(bands,band_height)
            do band=1,bands
                call paint_patch_edges([(band-1)*band_height+1,band*band_height])
            end do
            !$omp end parallel do
        else
            call paint_patch_edges()
        end if
        call buffer%paint(painter)
    contains

        subroutine paint_opaque_faces(rows)
            integer,optional,intent(in) :: rows(2)
            integer :: group,index

            do group=1,batch_count
                if(present(rows))then
                    if(outside_band(batches(group),rows,0.0_dp))cycle
                end if
                do index=batches(group)%first,batches(group)%last
                    if(translucent_faces)then
                        if(quad_opacity(quads(index))<255)cycle
                    end if
                    call paint_quad_fill(quads(index),255,rows)
                end do
            end do
        end subroutine paint_opaque_faces

        subroutine add_batch(first,points)
            integer,intent(in) :: first
            real(dp),intent(in) :: points(:,:)

            batch_count=batch_count+1
            batches(batch_count)=face_batch(first,used,minval(points(2,:)),maxval(points(2,:)))
        end subroutine add_batch

        logical function outside_band(group,rows,margin) result(outside)
            type(face_batch),intent(in) :: group
            integer,intent(in) :: rows(2)
            real(dp),intent(in) :: margin

            outside=group%ymax+margin<lower(2)+(rows(1)-1)*real(pixel_step,dp).or. &
                    group%ymin-margin>lower(2)+rows(2)*real(pixel_step,dp)
        end function outside_band

        subroutine paint_patch_edges(rows)
            integer,optional,intent(in) :: rows(2)
            integer :: index,suppressed
            real(dp) :: ymin,ymax

            if(present(rows))then
                ymin=lower(2)+(rows(1)-1)*real(pixel_step,dp)-5.0_dp
                ymax=lower(2)+rows(2)*real(pixel_step,dp)+5.0_dp
            end if
            do index=1,size(objects)
                if(.not.cad_fill(index).or.objects(index)%kind==1)cycle
                if(present(rows))then
                    if(patch_y(2,index)<ymin.or.patch_y(1,index)>ymax)cycle
                end if
                suppressed=0
                if(objects(index)%kind==2.and.allocated(smooth_edges))suppressed=smooth_edges(objects(index)%variant)
                call draw_patch_lines(s,objects(index),bias,camera%scale,suppressed,buffer,rows)
            end do
        end subroutine paint_patch_edges

        logical function mesh_edges_highlighted(part) result(highlighted)
            integer,intent(in) :: part

            associate(piece=>parts(part))
                highlighted=allocated(selection(part)%selected).or. &
                    all(s%canvas_gesture%viewport_mesh_hover(:2)==[piece%mesh,piece%part])
            end associate
        end function mesh_edges_highlighted

        subroutine stage_shared_mesh_edges()
            integer :: budget,piece,group,nodes,stat,strides(3),dim,band,reuse
            logical :: regular

            allocate(shared_edges(size(parts)),stat=stat)
            if(stat/=0)return
            budget=shared_edge_table_bytes
            do piece=1,size(parts)
                group=mesh_batch(piece)
                if(group==0.or.mesh_edges_highlighted(piece))cycle
                nodes=size(parts(piece)%points,2)
                if(nodes>budget/3)cycle
                reuse=0
                do band=1,bands
                    if(.not.outside_band(batches(group),[(band-1)*band_height+1,band*band_height],2.0_dp*pixel_step))then
                        reuse=reuse+1
                        if(reuse==2)exit
                    end if
                end do
                if(reuse<2)cycle
                allocate(shared_edges(piece)%uses(3,nodes),stat=stat)
                if(stat/=0)cycle
                associate(mesh_part=>parts(piece))
                    strides=[1,mesh_part%counts(1),product(mesh_part%counts(:2))]
                    dim=s%document%meshes(mesh_part%mesh)%kind
                end associate
                call tabulate_shared_grid_edge_counts(quads(batches(group)%first:batches(group)%last),strides(:dim), &
                    shared_edges(piece)%uses,regular)
                if(regular)then
                    budget=budget-3*nodes
                else
                    deallocate(shared_edges(piece)%uses)
                end if
            end do
        end subroutine stage_shared_mesh_edges

        subroutine paint_mesh_edge_band(rows)
            integer,optional,intent(in) :: rows(2)
            integer(int8),allocatable :: edge_uses(:,:)
            integer :: piece,group

            do piece=1,size(parts)
                group=mesh_batch(piece)
                if(group==0)cycle
                if(present(rows))then
                    if(outside_band(batches(group),rows,2.0_dp*pixel_step))cycle
                end if
                call paint_mesh_edges(piece,batches(group)%first,batches(group)%last,edge_uses,rows)
            end do
        end subroutine paint_mesh_edge_band

        subroutine paint_mesh_edges(part,first,last,edge_uses,rows)
            integer,intent(in) :: part,first,last
            integer(int8),allocatable,intent(inout) :: edge_uses(:,:)
            integer,optional,intent(in) :: rows(2)
            integer :: index,strides(3),dim
            logical :: highlighted

            associate(piece=>parts(part))
                highlighted=mesh_edges_highlighted(part)
                if(allocated(shared_edges))then
                    if(allocated(shared_edges(part)%uses))then
                        strides=[1,piece%counts(1),product(piece%counts(:2))]
                        dim=s%document%meshes(piece%mesh)%kind
                        call buffer%grid_edges(piece%points,shared_edges(part)%uses,strides(:dim), &
                            mesh_ink,shared_mesh_opacity,0.85_dp,bias,rows)
                        return
                    end if
                end if
                if(motion.and..not.highlighted.and..not.light.and..not.piece%overview)return
                if(.not.(highlighted.or.light))then
                    if(paint_shared_mesh_edges(piece,quads(first:last),edge_uses,rows))return
                end if
                do index=first,last
                    call paint_mesh_quad_edges(quads(index),rows)
                end do
            end associate
        end subroutine paint_mesh_edges

        logical function paint_shared_mesh_edges(piece,faces,edge_uses,rows) result(painted)
            integer(int8),allocatable,intent(inout) :: edge_uses(:,:)
            integer,optional,intent(in) :: rows(2)
            type(projected_mesh_part),intent(in) :: piece
            type(screen_quad),intent(in) :: faces(:)
            integer :: strides(3),dim,nodes,status
            logical :: regular

            painted=.false.
            dim=s%document%meshes(piece%mesh)%kind
            strides=[1,piece%counts(1),product(piece%counts(:2))]
            nodes=size(piece%points,2)
            if(allocated(edge_uses))then
                if(size(edge_uses,2)<nodes)deallocate(edge_uses)
            end if
            if(.not.allocated(edge_uses))then
                allocate(edge_uses(3,nodes),stat=status)
                if(status/=0)return
            end if
            call tabulate_shared_grid_edge_counts(faces,strides(:dim),edge_uses(:,:nodes),regular)
            if(.not.regular)return
            call buffer%grid_edges(piece%points,edge_uses(:,:nodes),strides(:dim),mesh_ink,shared_mesh_opacity,0.85_dp,bias,rows)
            painted=.true.
        end function paint_shared_mesh_edges

        subroutine stage_face(points,patch,face,object_index)
            real(dp),intent(in) :: points(:,:)
            type(projected_patch),intent(in) :: patch
            integer,intent(in) :: face,object_index
            integer :: axes(2),face_counts(2),before

            call projected_face_axes(patch,face,axes,face_counts)
            before=used
            call append_face(quads,used,points,face_counts,[width,height],face,object_index,patch%selected)
            if(used>before)call add_batch(before+1,points)
        end subroutine stage_face

        subroutine shade_batch(index)
            integer,intent(in) :: index
            integer :: patch_id,face,axes(2),face_counts(2)

            associate(quad=>quads(batches(index)%first))
                patch_id=quad%object
                face=quad%face
            end associate
            associate(patch=>objects(patch_id),colors=>shading(face,patch_id))
                call projected_face_axes(patch,face,axes,face_counts)
                if(patch%kind==3)then
                    colors%rgb=shade_face(s,patch,patch%boundary(face)%points,face_counts,face,camera%scale)
                else
                    colors%rgb=shade_face(s,patch,patch%points,face_counts,face,camera%scale)
                end if
            end associate
        end subroutine shade_batch

        integer function quad_opacity(quad) result(opacity)
            type(screen_quad),intent(in) :: quad
            logical :: picked

            if(quad%mesh_part==0)then
                opacity=objects(quad%object)%opacity
            else
                associate(piece=>parts(quad%mesh_part))
                    picked=cell_selected(quad%mesh_part,quad%mesh_cell)
                    opacity=255
                    if(s%document%meshes(piece%mesh)%kind==3.and.s%mesh_view==mesh_lattice.and..not.picked)opacity=130
                end associate
            end if
        end function quad_opacity

        subroutine paint_quad_fill(quad,opacity,rows)
            type(screen_quad),intent(in) :: quad
            integer,intent(in) :: opacity
            integer,optional,intent(in) :: rows(2)
            real(dp) :: points(3,4),rgb(3,4)
            type(QColor) :: color
            logical :: picked

            if(quad%mesh_part==0)then
                associate(patch=>objects(quad%object))
                    if(patch%kind==3)then
                        points=patch%boundary(quad%face)%points(:,quad%vertices)
                    else
                        points=patch%points(:,quad%vertices)
                    end if
                end associate
            else
                points=parts(quad%mesh_part)%points(:,quad%vertices)
            end if
            if(present(rows))then
                if(maxval(points(2,:))<lower(2)+(rows(1)-1)*real(pixel_step,dp).or. &
                    minval(points(2,:))>lower(2)+rows(2)*real(pixel_step,dp))return
            end if

            if(quad%mesh_part==0)then
                rgb=shading(quad%face,quad%object)%rgb(:,quad%vertices)
                call buffer%triangle(points(:,first_triangle),rgb(:,first_triangle),opacity,rows)
                call buffer%triangle(points(:,second_triangle),rgb(:,second_triangle),opacity,rows)
            else
                picked=cell_selected(quad%mesh_part,quad%mesh_cell)
                color=mesh_face_color(points,[1,2,3,4],camera%scale,quad%selected,picked,opacity)
                call buffer%flat_quad(points,real([color%r,color%g,color%b],dp),opacity,rows)
            end if
        end subroutine paint_quad_fill

        subroutine paint_mesh_quad_edges(quad,rows)
            integer,optional,intent(in) :: rows(2)
            type(screen_quad),intent(in) :: quad
            real(dp) :: points(3,4),line_rgb(3),thickness
            integer :: step,next
            logical :: picked,hovered

            associate(piece=>parts(quad%mesh_part))
                picked=cell_selected(quad%mesh_part,quad%mesh_cell)
                hovered=quad%mesh_cell>0.and.all(s%canvas_gesture%viewport_mesh_hover==[piece%mesh,piece%part,quad%mesh_cell])
                if(motion.and..not.(picked.or.hovered.or.quad%mesh_cell==0))return
                points=piece%points(:,quad%vertices)
            end associate
            if(light.and..not.(hovered.or.picked))then
                if(maxval(maxval(points(:2,:),dim=2)-minval(points(:2,:),dim=2))<=3.0_dp*pixel_step)return
            end if
            line_rgb=mesh_ink
            thickness=0.85_dp
            if(hovered)then
                line_rgb=hover_ink
                thickness=1.5_dp
            end if
            if(picked)then
                line_rgb=[252.0_dp,211.0_dp,255.0_dp]
                thickness=1.85_dp
            end if
            do step=1,4
                next=mod(step,4)+1
                call buffer%line(points(:,step),points(:,next),line_rgb,merge(245,180,picked),thickness,bias,rows)
            end do
        end subroutine paint_mesh_quad_edges

        subroutine draw_sections(edges)
            logical,intent(in) :: edges
            real(dp) :: rgb(3),points(3,3),line_rgb(3),thickness
            type(QColor) :: color
            integer :: part,face,vertex,next
            logical :: selected,picked,cell_hovered

            do part=1,size(parts)
                if(.not.allocated(parts(part)%section_faces))cycle
                associate(piece=>parts(part))
                    selected=.not.s%presenting.and.piece%mesh==s%selected_mesh
                    do face=1,size(piece%section_faces)
                        associate(poly=>piece%section_faces(face))
                            if(.not.poly%front.and..not.wireframe)cycle
                            picked=cell_selected(part,poly%cell)
                            cell_hovered=all(s%canvas_gesture%viewport_mesh_hover==[piece%mesh,piece%part,poly%cell])
                            if(edges)then
                                line_rgb=[208.0_dp,161.0_dp,100.0_dp]
                                thickness=0.85_dp
                                if(poly%side==0)line_rgb=[103.0_dp,210.0_dp,205.0_dp]
                                if(cell_hovered)then
                                    line_rgb=hover_ink
                                    thickness=1.5_dp
                                end if
                                if(picked)then
                                    line_rgb=[252.0_dp,211.0_dp,255.0_dp]
                                    thickness=1.85_dp
                                end if
                                if(wireframe)call painter%setPen(QPen(QColor(nint(line_rgb(1)),nint(line_rgb(2)), &
                                    nint(line_rgb(3)),230),thickness))
                                do vertex=1,poly%count
                                    next=mod(vertex,poly%count)+1
                                    if(wireframe)then
                                        call painter%drawLine(poly%points(1,vertex),poly%points(2,vertex), &
                                            poly%points(1,next),poly%points(2,next))
                                    else
                                        call buffer%line(poly%points(:,vertex),poly%points(:,next),line_rgb,230,thickness,bias)
                                    end if
                                end do
                            else
                                color=mesh_section_color(poly,camera%scale,selected,picked,255)
                                rgb=real([color%r,color%g,color%b],dp)
                                do vertex=2,poly%count-1
                                    points=poly%points(:,[1,vertex,vertex+1])
                                    call buffer%triangle(points,spread(rgb,2,3),255)
                                end do
                            end if
                        end associate
                    end do
                end associate
            end do
        end subroutine draw_sections

        logical function cell_selected(part,cell) result(selected)
            integer,intent(in) :: part,cell

            selected=.false.
            if(.not.allocated(selection(part)%selected))return
            if(cell<1.or.cell>size(selection(part)%selected))return
            selected=selection(part)%selected(cell)
        end function cell_selected

    end subroutine paint_viewport_geometry

    subroutine index_mesh_cell_selection(s,parts,selection)
        type(studio_t),intent(in) :: s
        type(projected_mesh_part),intent(in) :: parts(:)
        type(mesh_cell_selection),intent(inout) :: selection(:)
        integer,allocatable :: mesh_ranges(:,:)
        integer :: i,mesh

        if(size(parts)==0.or.s%presenting)return
        allocate(mesh_ranges(2,maxval(parts%mesh)),source=0)
        do i=1,size(parts)
            mesh=parts(i)%mesh
            if(mesh_ranges(1,mesh)==0)mesh_ranges(1,mesh)=i
            mesh_ranges(2,mesh)=i
        end do
        if(allocated(s%selection%items))then
            do i=1,s%selection%count()
                associate(target=>s%selection%items(i))
                    if(target%category/=selection_mesh.or.target%item<1.or.target%part<1)cycle
                    call mark_cell(target%id,target%part,target%item)
                end associate
            end do
        else if(s%selected_mesh>0.and.all(s%mesh_cell(:2)>0))then
            call mark_cell(s%selected_mesh,s%mesh_cell(1),s%mesh_cell(2))
        end if
    contains
        subroutine mark_cell(mesh,part,cell)
            integer,intent(in) :: mesh,part,cell
            integer :: lower,upper,index,total

            if(mesh<1.or.mesh>size(mesh_ranges,2))return
            lower=mesh_ranges(1,mesh)
            upper=mesh_ranges(2,mesh)
            if(lower==0)return
            do while(lower<=upper)
                index=lower+(upper-lower)/2
                associate(current=>parts(index))
                    if(current%part==part)then
                        total=size(s%document%meshes(mesh)%parts(part)%cells,1)
                        if(cell>total)return
                        if(.not.allocated(selection(index)%selected))allocate(selection(index)%selected(total),source=.false.)
                        selection(index)%selected(cell)=.true.
                        return
                    end if
                    if(current%part<part)then
                        lower=index+1
                    else
                        upper=index-1
                    end if
                end associate
            end do
        end subroutine mark_cell
    end subroutine index_mesh_cell_selection

    subroutine viewport_geometry_bounds(objects,parts,canvas,lower,upper,patch_y)
        type(projected_patch),intent(in) :: objects(:)
        type(projected_mesh_part),intent(in) :: parts(:)
        integer,intent(in) :: canvas(2)
        integer,intent(out) :: lower(2),upper(2)
        real(dp),intent(out) :: patch_y(2,size(objects))
        real(dp) :: lo(2),hi(2),patch_lo(2),patch_hi(2)
        integer :: i,side

        lo=real(canvas,dp)
        hi=0.0_dp
        do i=1,size(objects)
            associate(patch=>objects(i))
                if(patch%kind==3)then
                    patch_lo=huge(1.0_dp)
                    patch_hi=-huge(1.0_dp)
                    do side=1,6
                        patch_lo=min(patch_lo,minval(patch%boundary(side)%points(:2,:),dim=2))
                        patch_hi=max(patch_hi,maxval(patch%boundary(side)%points(:2,:),dim=2))
                    end do
                else
                    patch_lo=minval(patch%points(:2,:),dim=2)
                    patch_hi=maxval(patch%points(:2,:),dim=2)
                end if
                lo=min(lo,patch_lo)
                hi=max(hi,patch_hi)
                patch_y(:,i)=[patch_lo(2),patch_hi(2)]
            end associate
        end do
        do i=1,size(parts)
            lo=min(lo,minval(parts(i)%points(:2,:),dim=2))
            hi=max(hi,maxval(parts(i)%points(:2,:),dim=2))
        end do
        lower=floor(min(real(canvas,dp),max(0.0_dp,lo-6.0_dp)))
        upper=ceiling(min(real(canvas,dp),max(0.0_dp,hi+6.0_dp)))
    end subroutine viewport_geometry_bounds

    subroutine append_face(quads,used,points,counts,canvas,side,object,selected)
        type(screen_quad),intent(inout) :: quads(:)
        integer,intent(inout) :: used
        real(dp),intent(in) :: points(:,:)
        integer,intent(in) :: counts(2),canvas(2),side,object
        logical,intent(in) :: selected
        integer :: i,j,base,vertices(4),width
        real(dp) :: x(4),y(4),right,bottom

        width=counts(1)
        right=real(canvas(1),dp)
        bottom=real(canvas(2),dp)
        do j=1,counts(2)-1
            do i=1,width-1
                base=i+(j-1)*width
                vertices=base+[0,1,width+1,width]
                x=points(1,vertices)
                if(maxval(x)<0.0_dp.or.minval(x)>right)cycle
                y=points(2,vertices)
                if(maxval(y)<0.0_dp.or.minval(y)>bottom)cycle
                used=used+1
                quads(used)=screen_quad(vertices,side,object,0.25_dp*sum(points(3,vertices)),selected)
            end do
        end do
    end subroutine append_face

    function shade_face(s,patch,points,counts,side,scale) result(rgb)
        type(studio_t),intent(in) :: s
        type(projected_patch),intent(in) :: patch
        integer,intent(in) :: counts(2),side
        real(dp),intent(in) :: points(:,:),scale
        real(dp),allocatable :: rgb(:,:)
        real(dp),parameter :: main_light(3)=[-0.38_dp,-0.45_dp,0.808_dp],fill_light(3)=[0.78_dp,0.32_dp,0.54_dp], &
            halfway(3)=[-0.204_dp,-0.241_dp,0.948_dp]
        real(dp) :: base(3),a(3),b(3),normal(3),length,light,gloss,color(3)
        integer :: i,j,vertex,fa,fb,sa,sb,width
        logical :: selected,hovered

        width=counts(1)
        allocate(rgb(3,product(counts)))
        base=[76.0_dp,128.0_dp,154.0_dp]
        if(patch%kind==3)base=[108.0_dp,130.0_dp,155.0_dp]
        if(all(patch%rgb>=0))base=real(patch%rgb,dp)
        selected=feature_selected(patch,pick_face,side)
        hovered=.not.s%presenting.and..not.selected.and. &
            all(s%canvas_gesture%viewport_hover==[patch%kind,patch%variant,pick_face,side])
        do j=1,counts(2)
            sa=merge(width,0,j>1)
            sb=merge(width,0,j<counts(2))
            do i=1,width
                fa=merge(1,0,i>1)
                fb=merge(1,0,i<width)
                vertex=i+(j-1)*width
                a=points(:,vertex+fb)-points(:,vertex-fa)
                b=points(:,vertex+sb)-points(:,vertex-sa)
                a(:2)=a(:2)/scale
                b(:2)=b(:2)/scale
                normal=[a(2)*b(3)-a(3)*b(2),a(3)*b(1)-a(1)*b(3),a(1)*b(2)-a(2)*b(1)]
                length=norm2(normal)
                if(length>tiny(1.0_dp))then
                    normal=sign(1.0_dp,normal(3))*normal/length
                else
                    normal=[0.0_dp,0.0_dp,1.0_dp]
                end if
                light=0.56_dp+0.40_dp*max(0.0_dp,dot_product(normal,main_light))+0.13_dp*max(0.0_dp,dot_product(normal,fill_light))
                gloss=24.0_dp*max(0.0_dp,dot_product(normal,halfway))**16
                color=min(255.0_dp,light*base+gloss)
                if(hovered)color=0.88_dp*color+0.12_dp*hover_ink
                if(selected)color=0.70_dp*color+0.30_dp*selection_ink
                rgb(:,vertex)=color
            end do
        end do
    end function shade_face

    subroutine draw_patch_lines(s,patch,bias,scale,suppressed_edges,buffer,rows,painter)
        type(QPainter),optional,intent(inout) :: painter
        integer,optional,intent(in) :: rows(2)
        type(studio_t),intent(in) :: s
        type(projected_patch),intent(in) :: patch
        real(dp),intent(in) :: bias,scale
        integer,intent(in) :: suppressed_edges
        type(viewport_depth_t),intent(inout),optional :: buffer
        real(dp) :: ink(3),width,pen_ink(3),pen_width
        real(dp),allocatable :: edge_points(:,:)
        integer :: edge,step,sides(2),vertex,alpha,hover(2),pen_alpha
        logical :: selected,emphasized,prehighlight,edges,wireframe,closed(3)

        hover=0
        pen_ink=0.0_dp; pen_width=0.0_dp; pen_alpha=-1
        if(all(s%canvas_gesture%viewport_hover(:2)==[patch%kind,patch%variant]))hover=s%canvas_gesture%viewport_hover(3:)
        selected=(patch%selection_marked.and.patch%feature==0).or.patch%group_member
        wireframe=s%viewport_style==viewport_wireframe.or.(patch%selected.and..not.s%layers(1))
        edges=s%geometry_edges.or.wireframe
        if(patch%kind==1)then
            ink=[242.0_dp,195.0_dp,129.0_dp]
            if(all(patch%rgb>=0))ink=real(patch%rgb,dp)
            width=2.1_dp
            if(patch%is_point)width=5.0_dp
            if(selected)then
                call draw_path(patch%points,selection_ink,patch%opacity,width+3.0_dp)
            else if(hover(1)>0)then
                call draw_path(patch%points,hover_ink,patch%opacity,width+2.0_dp)
            end if
            call draw_path(patch%points,ink,patch%opacity,width)
            return
        end if
        closed=.false.
        if(edges.and..not.wireframe)then
            closed(:patch%kind)=[(smooth_closed_axis(patch,step,scale),step=1,patch%kind)]
        end if
        do edge=1,edge_total(patch%kind)
            sides=patch_edge_boundaries(patch%kind,edge)
            emphasized=feature_selected(patch,pick_edge,edge)
            if(sides(1)>0)emphasized=emphasized.or.feature_selected(patch,pick_face,sides(1))
            if(sides(2)>0)emphasized=emphasized.or.feature_selected(patch,pick_face,sides(2))
            if(patch%kind==2)emphasized=emphasized.or.feature_selected(patch,pick_face,1)
            prehighlight=all(hover==[pick_edge,edge]).or.(hover(1)==pick_face.and.any(sides==hover(2)))
            if(patch%kind==2)prehighlight=prehighlight.or.hover(1)==pick_face
            if(.not.(edges.or.selected.or.prehighlight.or.emphasized))cycle
            if(.not.(wireframe.or.prehighlight.or.emphasized))then
                if(patch%kind==2)then
                    if(closed((edge+1)/2))cycle
                else
                    if(any(closed((sides+1)/2)))cycle
                end if
                if(.not.selected.and.btest(suppressed_edges,edge-1))cycle
            end if
            ink=edge_ink
            alpha=180
            width=0.95_dp
            if(wireframe)then
                ink=[165.0_dp,203.0_dp,222.0_dp]
                if(all(patch%rgb>=0))ink=real(patch%rgb,dp)
            end if
            if(prehighlight)then
                ink=hover_ink; alpha=235; width=1.55_dp
            end if
            if(selected)then
                ink=selection_ink; alpha=215; width=1.45_dp
            end if
            if(emphasized)then
                ink=selection_ink; alpha=255; width=2.5_dp
            end if
            edge_points=projected_edge(patch,edge,sides)
            call draw_path(edge_points,ink,alpha,width)
        end do
        do vertex=1,2**patch%kind
            emphasized=feature_selected(patch,pick_vertex,vertex)
            if(.not.emphasized.and..not.all(hover==[pick_vertex,vertex]))cycle
            step=corner_sample(patch%counts,patch%kind,vertex)
            ink=hover_ink
            if(emphasized)ink=selection_ink
            call draw_path(patch%points(:,step:step),ink,255,merge(8.0_dp,6.0_dp,emphasized))
        end do
    contains
        subroutine draw_path(points,rgb,opacity,thickness)
            real(dp),intent(in) :: points(:,:),rgb(3),thickness
            integer,intent(in) :: opacity
            type(QColor) :: color
            integer :: n

            n=size(points,2)
            if(n==0)return
            if(present(buffer))then
                call buffer%polyline(points,rgb,opacity,thickness,bias,rows)
            else
                color=QColor(nint(rgb(1)),nint(rgb(2)),nint(rgb(3)),opacity)
                if(n==1)then
                    call painter%setPen(QPen(style=Qt_NoPen))
                    call painter%setBrush(color)
                    call draw_dot(painter,points(:2,1),0.5_dp*thickness)
                else
                    if(opacity/=pen_alpha.or.thickness/=pen_width.or.any(rgb/=pen_ink))then
                        call painter%setPen(QPen(color,thickness))
                        pen_ink=rgb; pen_width=thickness; pen_alpha=opacity
                    end if
                    if(n==2)then
                        call painter%drawLine(points(1,1),points(2,1),points(1,2),points(2,2))
                    else
                        call painter%drawPolyline(points(1,:),points(2,:))
                    end if
                end if
            end if
        end subroutine draw_path
    end subroutine draw_patch_lines

    pure logical function feature_selected(patch,feature,item) result(selected)
        type(projected_patch),intent(in) :: patch
        integer,intent(in) :: feature,item

        selected=(patch%feature==feature.and.patch%feature_number==item).or.btest(patch%selected_features(feature),item-1)
    end function feature_selected

    logical function smooth_closed_axis(patch,axis,scale) result(closed)
        type(projected_patch),intent(in) :: patch
        integer,intent(in) :: axis
        real(dp),intent(in) :: scale
        integer :: first,second,i,j,start,finish,stride(3)
        real(dp) :: a(3),b(3),separation(3),size(3),tolerance,length

        closed=.false.
        if(patch%counts(axis)<4)return
        first=mod(axis,3)+1
        second=mod(axis+1,3)+1
        stride=[1,patch%counts(1),product(patch%counts(:2))]
        size=maxval(patch%points,dim=2)-minval(patch%points,dim=2)
        size(:2)=size(:2)/scale
        tolerance=1.0e-7_dp*maxval(size)
        do j=0,patch%counts(second)-1
            do i=0,patch%counts(first)-1
                start=1+i*stride(first)+j*stride(second)
                finish=start+(patch%counts(axis)-1)*stride(axis)
                separation=patch%points(:,start)-patch%points(:,finish)
                separation(:2)=separation(:2)/scale
                if(norm2(separation)>tolerance)then
                    closed=.false.
                    return
                end if
                a=patch%points(:,start+stride(axis))-patch%points(:,start)
                b=patch%points(:,finish)-patch%points(:,finish-stride(axis))
                a(:2)=a(:2)/scale; b(:2)=b(:2)/scale
                length=norm2(a)*norm2(b)
                if(length<=tiny(1.0_dp))cycle
                if(dot_product(a,b)<0.92_dp*length)then
                    closed=.false.
                    return
                end if
                closed=.true.
            end do
        end do
    end function smooth_closed_axis

    subroutine index_smooth_joins(s,edges)
        type(studio_t),intent(in) :: s
        integer,allocatable,intent(out) :: edges(:)
        integer :: group,i

        if(.not.allocated(s%document%scene%catalog(2)%entries))return
        if(.not.allocated(s%document%multipatches%groups))return
        allocate(edges(size(s%document%scene%catalog(2)%entries)),source=0)
        do group=1,size(s%document%multipatches%groups)
            associate(assembly=>s%document%multipatches%groups(group))
                if(assembly%definition%kind/=2.or..not.allocated(assembly%definition%joins))cycle
                if(.not.allocated(assembly%validation%joins))cycle
                do i=1,min(size(assembly%definition%joins),size(assembly%validation%joins))
                    associate(join=>assembly%definition%joins(i))
                        if(join%continuity<1.or..not.assembly%validation%joins(i)%valid)cycle
                        call suppress_edge(join%patch_a,join%side_a,join%patch_b)
                        call suppress_edge(join%patch_b,join%side_b,join%patch_a)
                    end associate
                end do
            end associate
        end do
    contains
        subroutine suppress_edge(id,side,neighbor)
            integer,intent(in) :: id,side,neighbor

            if(id<1.or.id>size(edges).or.side<1.or.side>4)return
            if(scene_patch_drawn(s,2,neighbor))edges(id)=ibset(edges(id),side-1)
        end subroutine suppress_edge
    end subroutine index_smooth_joins

    recursive subroutine sort_quad_indices(quads,indices,first,last)
        type(screen_quad),intent(in) :: quads(:)
        integer,intent(inout) :: indices(:)
        integer,intent(in) :: first,last
        real(dp) :: pivot
        integer :: i,j,swapped

        if(first>=last)return
        pivot=quads(indices(first+(last-first)/2))%depth
        i=first; j=last
        do
            do while(quads(indices(i))%depth<pivot); i=i+1; end do
            do while(quads(indices(j))%depth>pivot); j=j-1; end do
            if(i>j)exit
            swapped=indices(i); indices(i)=indices(j); indices(j)=swapped
            i=i+1; j=j-1
            if(i>j)exit
        end do
        if(first<j)call sort_quad_indices(quads,indices,first,j)
        if(i<last)call sort_quad_indices(quads,indices,i,last)
    end subroutine sort_quad_indices

end module studio_viewport_geometry
