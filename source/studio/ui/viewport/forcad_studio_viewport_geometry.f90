module forcad_studio_viewport_geometry
    use forcad_studio_view_options, only: view_fields,opt_edge_color,opt_edge_width,opt_edge_alpha,opt_mesh_color,opt_mesh_width, &
        opt_mesh_alpha,opt_select_color,opt_select_width,opt_select_alpha
    use forcad_studio_viewport_mesh, only: project_visible_meshes,mesh_ink_rgb, mesh_selection_rgb, mesh_alpha, projected_mesh_part, &
        mesh_covered_patches, add_mesh_faces, mesh_face_color, mesh_section_color
    use forcad_core, only: cad_grid => grid, frame_t => frame
    use forcad_render, only: camera_t => camera, &
        render_context, light_t => light, scene_t => scene, material_t => material, render_settings, &
        raster_t => raster, default_raster
    use forcad_studio_display_cache,only: viewport_light_cache,viewport_pass
    use forcad_studio_visibility, only: prepare_visibility
    use forcad_studio_lights,only: light_count,light_slots,world_light
    use forcad_studio_units,only: display_length,unit_m
    use forcad_studio_scene, only: default_material_rgb,effective_material_id,effective_material,texture_anchor_frame
    use forcad_studio_viewport_transform, only: transform_drag_matches
    use forcad_studio_textures, only: texture_exists
    use forcad_studio_materials, only: studio_material,same_illumination
    use, intrinsic :: iso_fortran_env, only: int8,int64
    use qt, only: QColor,QPainter,QPen,Qt_NoPen
    use forcad_studio_state, only: studio_t, dp, mesh_lattice, viewport_wireframe, scene_patch_drawn, viewport_stages_t, &
        viewport_radiance_t
    use forcad_studio_workspace_select, only: mesh_in_selection
    use forcad_studio_selection, only: selection_mesh
    use forcad_studio_viewport_camera, only: viewport_quad_intersects,viewport_sample_count,viewport_raster_step,viewport_preview_raster, &
        viewport_navigation_active,viewport_thread_count
    use forcad_studio_viewport_shapes, only: screen_quad,draw_dot,preview_transform,draw_projected_path
    use forcad_studio_viewport_scene, only: project_scene,projected_patch,corner_sample,edge_total,projected_edge_range,projected_face_axes, &
        pick_face,pick_edge,pick_vertex,face_opacity
    use forcad_studio_viewport_depth, only: viewport_depth_t,viewport_image_t

    implicit none(type,external)
    private
    public :: paint_viewport_geometry,paint_highlights,scene_rays

    real(dp),parameter :: dark_mesh_ink(3)=[47.0_dp,66.0_dp,80.0_dp]
    real(dp),parameter :: hover_ink(3)=[196.0_dp,230.0_dp,244.0_dp]
    real(dp),parameter :: mesh_ink(3)=[205.0_dp,164.0_dp,103.0_dp]
    integer,parameter :: parallel_face_count=256,parallel_raster_work=150000,rows_per_band=32

    type :: shared_placement
        type(frame_t) :: frame
        logical :: ready=.false.,valid=.false.
    end type

    type :: screen_bounds
        real(dp) :: lower(2),upper(2),near,far
    end type screen_bounds

    type :: band_list
        integer,allocatable :: start(:),items(:)
    end type band_list

    type :: face_batch
        ! A zero first index denotes an opaque CAD grid, drawn without an explicit quad list.
        integer :: first,last
        real(dp) :: ymin,ymax
        integer :: object=0,face=0,width=0,opacity=255,material=0
        integer :: slot=0
        type(material_t),pointer :: detail=>null()
    end type face_batch

    type :: face_colors
        type(render_context),allocatable :: overlay
        real(dp),allocatable :: rgb(:,:)
        integer :: opacity=255,batch=0
    end type face_colors

    type :: mesh_edge_index
        integer(int8),allocatable :: uses(:,:)
        integer,allocatable :: targets(:,:)
    end type

    type :: mesh_cell_selection
        logical,allocatable :: selected(:)
    end type mesh_cell_selection

contains

    pure function band_span(ymin,ymax,origin,height,bands) result(span)
        real(dp),intent(in) :: ymin,ymax,height
        integer,intent(in) :: origin,bands
        integer :: span(2)
        span(1)=1+int(max(0.0_dp,min(real(bands-1,dp),(ymin-origin)/height)))
        span(2)=1+int(max(0.0_dp,min(real(bands-1,dp),(ymax-origin)/height)))
        if(span(1)>1.and.ymin<=origin+(span(1)-1)*height)span(1)=span(1)-1
        if(ymin>ymax)span=[1,0]
    end function band_span

    ! Prefix counts preserve the supplied order. Avoid duplicating large faces
    ! into every band and retain direct traversal if storage is unavailable.
    pure subroutine build_band_list(span,bands,list,order)
        integer,intent(in) :: span(:,:),bands
        integer,optional,intent(in) :: order(:)
        type(band_list),intent(out) :: list
        integer :: row,i,group,status,slot
        integer,allocatable :: cursor(:)
        integer(int64) :: entries

        entries=sum(int(span(2,:)-span(1,:)+1,int64))
        if(entries>min(8_int64*size(span,2),int(huge(1)-1,int64)))return
        allocate(cursor(bands),stat=status)
        if(status/=0)return
        allocate(list%start(bands+1),source=0,stat=status)
        if(status/=0)return
        do i=1,size(span,2)
            do row=span(1,i),span(2,i)
                list%start(row+1)=list%start(row+1)+1
            end do
        end do
        list%start(1)=1
        do row=1,bands
            list%start(row+1)=list%start(row+1)+list%start(row)
        end do
        allocate(list%items(entries),stat=status)
        if(status/=0)return
        cursor=list%start(:bands)
        do i=1,size(span,2)
            group=i
            if(present(order))group=order(i)
            do row=span(1,group),span(2,group)
                slot=cursor(row)
                list%items(slot)=group
                cursor(row)=slot+1
            end do
        end do
    end subroutine build_band_list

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

    subroutine prepare_view_lights(s,camera,cache,interactive)
        logical,intent(in) :: interactive
        type(studio_t),intent(in) :: s
        type(camera_t),intent(in) :: camera
        type(viewport_light_cache),intent(inout) :: cache
        type(light_t) :: source
        real(dp) :: metres
        integer :: i,n,k
        logical :: changed,ok

        associate(lights=>s%document%scene%lights)
            n=light_count(lights)
            if(allocated(cache%inputs))then
                if(size(cache%inputs)/=n)deallocate(cache%inputs)
            end if
            changed=.not.allocated(cache%inputs)
            if(changed)allocate(cache%inputs(n))
            k=0
            do i=1,light_slots(lights)
                if(lights%items(i)%name=='')cycle
                k=k+1
                source=world_light(lights%items(i),s%document%frames)
                ! Preserve the light itself during navigation. Core already
                ! integrates finite emitters cheaply when shadows are disabled.
                if(interactive)source%shadows=.false.
                if(.not.changed)changed=.not.source%matches(cache%inputs(k))
                cache%inputs(k)=source
            end do
        end associate
        if(.not.changed.and.cache%unit==s%document%model_unit.and.all(cache%center==camera%center) &
            .and.all(cache%basis==camera%basis))return
        ! Unitless models use one metre per coordinate for physical falloff.
        metres=display_length(1.0_dp,s%document%model_unit,unit_m)
        call cache%illumination%lights%prepare(cache%inputs,camera,metres,ok)
        if(.not.ok)then
            cache%unit=-1
            return
        end if
        cache%unit=s%document%model_unit
        cache%center=camera%center
        cache%basis=camera%basis
    end subroutine

    logical function scene_rays(s) result(enabled)
        type(studio_t),intent(in) :: s
        enabled=.false.
        if(.not.s%display%render.or..not.s%display%geometry)return
        if(.not.allocated(s%document%scene%library%items))return
        associate(items=>s%document%scene%library%items)
            enabled=any(items%detail%reflection>0.or.items%detail%transmission>0)
        end associate
    end function

    subroutine paint_viewport_geometry(painter,s,camera,objects,parts,width,height,mesh_coverage, &
            display_quads,stages,radiance,lights,pass)
        type(viewport_pass),optional,intent(inout) :: pass
        type(viewport_light_cache),optional,target,intent(inout) :: lights
        type(viewport_light_cache),target :: local_lights
        type(viewport_light_cache),pointer :: cache_lights
        type(render_context) :: rig
        type(scene_t),pointer :: visibility
        type(render_context) :: mesh_light
        logical :: shadow_ready,shade_mesh,trace,unsupported,shadows
        type(viewport_radiance_t),optional,intent(inout) :: radiance
        type(viewport_stages_t),optional,intent(inout) :: stages
        type(QPainter),intent(inout) :: painter
        type(studio_t),intent(in) :: s
        type(camera_t),intent(in) :: camera
        type(projected_patch),intent(in) :: objects(:)
        type(projected_mesh_part),intent(in) :: parts(:)
        integer,intent(in) :: width,height
        logical,intent(in),optional :: mesh_coverage(:,:)
        integer(int64),intent(out) :: display_quads
        type(viewport_image_t) :: frame
        type(render_settings) :: key
        type(screen_quad),allocatable :: quads(:)
        type(face_colors),allocatable :: shading(:)
        integer,allocatable :: shade_index(:,:)
        type(mesh_cell_selection),allocatable :: selection(:)
        type(mesh_edge_index),allocatable :: edges(:)
        integer,allocatable :: smooth_edges(:),transparent(:)
        type(face_batch),allocatable :: batches(:)
        type(raster_t),target :: raster_cache
        type(scene_t),target :: local_scene
        type(material_t),allocatable,target :: frame_details(:)
        type(scene_t),pointer :: scene
        type(scene_t),pointer :: tracer
        type(shared_placement),allocatable :: shared(:)
        type(shared_placement) :: local
        integer :: last_anchor(2)
        real(dp),allocatable :: transparent_y(:,:)
        type(screen_bounds),allocatable :: patch_bounds(:,:),mesh_bounds(:)
        integer,allocatable :: mesh_first(:),face_order(:)
        integer(int64) :: grid_face_count,raster_start,raster_end
        integer(int64),allocatable :: band_ticks(:,:)
        integer :: batch_count,mesh_group,mesh_count,group,mapped_faces
        integer :: capacity,used,transparent_count,object,part,side,primitive,lower(2),upper(2),pixel_step
        integer :: threads,bands,band,band_height,extent(2),job,first,light_samples
        integer(int64) :: deadline,now,rate
        logical :: interactive,resume,slice_colors,near_cut,direct_pick,separate
        logical,allocatable :: complete(:)
        integer,allocatable :: band_order(:)
        type(band_list) :: opaque_bands,transparent_bands,mesh_bands,ink_bands
        integer :: samples,last_curve,shaded
        logical :: failed,has_sections,capture,parallel,ray_work,dense,has_outlines
        real(dp) :: bias,patch_y(2,size(objects)),cad_margin,mesh_margin,transparency,field_width
        logical :: field_lines
        integer :: shared_mesh_opacity(4),copies
        logical :: cad_fill(size(objects)),wireframe,light,translucent_faces
        logical,allocatable :: selected_mesh(:)
        logical,allocatable :: coverage(:,:)

        nullify(visibility,tracer)
        scene=>local_scene
        cache_lights=>local_lights
        if(present(lights))cache_lights=>lights
        if(s%display%render.and.allocated(cache_lights%illumination%sky).and..not.cache_lights%sky_failed)rig%environment=>cache_lights%illumination%sky
        if(allocated(cache_lights%visibility_warning))deallocate(cache_lights%visibility_warning)
        cache_lights%unsupported_boundary=.false.
        shade_mesh=.false.
        shadows=.false.
        trace=.false.
        interactive=present(pass).and.viewport_navigation_active(s).and..not.allocated(cache_lights%output)
        separate=.false.
        if(present(pass))then
            separate=pass%separate
            call move_alloc(pass%done,complete)
        end if
        last_anchor=0
        if(s%display%render.and.light_slots(s%document%scene%lights)>0)then
            call prepare_view_lights(s,camera,cache_lights,interactive)
            if(cache_lights%illumination%lights%count()>0)rig%sources=>cache_lights%illumination%lights
            shadows=cache_lights%illumination%lights%receivers/=0
        end if
        display_quads=0_int64
        if(s%options%nurbs().and.allocated(cache_lights%output))then
            trace=.true.
            capture=.true.
            call prepare_rays()
            return
        end if
        ! The sampled silhouette can miss the viewport even where the CAD
        ! surface crosses it. Keep the world index independent of raster culling.
        direct_pick=s%options%nurbs().and.s%display%geometry.and..not.interactive.and.s%viewport_style/=viewport_wireframe
        capture=.false.
        if(size(objects)+size(parts)==0)then
            if(direct_pick)call prepare_rays()
            return
        end if
        ! A shared edge can appear in up to four quads. Match repeated alpha
        ! composition in the single grid pass, without extra work per edge.
        transparency=1-s%options%alpha(opt_mesh_alpha)/255.0_dp
        do copies=1,size(shared_mesh_opacity)
            shared_mesh_opacity(copies)=nint(255*(1-transparency**copies))
        end do
        cad_margin=1+max(4.0_dp,0.5_dp*s%options%value(opt_edge_width),4*s%options%value(opt_select_width))
        mesh_margin=1+max(1.0_dp,0.425_dp*s%options%value(opt_mesh_width),0.925_dp*s%options%value(opt_select_width))
        field_lines=.false.
        field_width=0
        if(any(parts%field))then
            field_lines=s%document%meshes(s%document%field_view%mesh)%kind==1
            if (field_lines) then
                field_width=3*s%options%value(opt_mesh_width)
                mesh_margin=max(mesh_margin,1+field_width/2)
            end if
        end if
        key=render_settings()
        if(s%display%render)key=s%document%scene%light
        if(present(radiance))then
            capture=key%hdr.and.s%viewport_style/=viewport_wireframe
            if(capture.and.radiance%valid)then
                call redisplay(radiance)
                if(radiance%reused)then
                    if(direct_pick)call prepare_rays()
                    return
                end if
            end if
            radiance%valid=.false.
        end if
        if(present(mesh_coverage))then
            call mark_unmeshed_patches(objects,mesh_coverage,cad_fill)
        else
            call mesh_covered_patches(s,coverage)
            call mark_unmeshed_patches(objects,coverage,cad_fill)
        end if
        ! Keep a stable mask per visible part across the parallel raster bands.
        if(size(parts)>0)allocate(selection(size(parts)))
        wireframe=s%viewport_style==viewport_wireframe
        if(wireframe)then
            call painter%save()
            do object=1,size(objects)
                associate(patch=>objects(object))
                    if(s%section%mode>0.and.patch%kind==3.and..not.cad_fill(object))cycle
                    call draw_patch_lines(s,patch,0.0_dp,camera,0,painter=painter)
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
        if(.not.separate.and.size(parts)>0)call index_mesh_cell_selection(s,parts,selection)
        allocate(patch_bounds(6,size(objects)),mesh_bounds(size(parts)))
        call viewport_geometry_bounds(camera,objects,parts,[width,height],lower,upper,patch_y,patch_bounds,mesh_bounds, &
            1+max(cad_margin,mesh_margin))
        if(any(lower>=upper))then
            if(direct_pick)call prepare_rays()
            return
        end if
        ! Project the world-space source once. Opaque bands and transparent faces share this snapshot.
        if(key%point)key%position=camera%project(key%position)
        light=viewport_preview_raster(s)
        if(any(objects%kind==2))call index_smooth_joins(s,smooth_edges)
        allocate(batches(6*count(cad_fill.and.objects%kind==3)+count(cad_fill.and.objects%kind==2)+size(parts)))
        near_cut=.false.
        if(camera%distance>0)near_cut=any(mesh_bounds%near>camera%distance-camera%near)
        grid_face_count=0
        batch_count=0
        shaded=0
        mapped_faces=0
        capacity=0
        used=0
        last_curve=0
        has_outlines=s%geometry_edges.or.(.not.separate.and.any(s%canvas_gesture%viewport_hover(3:)/=0))
        do object=1,size(objects)
            associate(patch=>objects(object))
                if(.not.cad_fill(object))cycle
                if(patch%kind==1)then
                    last_curve=object
                    cycle
                end if
                ! In a plain shaded frame only selected or hovered patches
                ! need the stroke pass. Wireframe was handled above.
                if(.not.separate.and..not.has_outlines)has_outlines=patch%selected.or.patch%selection_marked.or.patch%group_member.or. &
                    patch%feature/=0.or.any(patch%selected_features/=0)
                if(patch%selected.and..not.s%layers(1))cycle
                if(patch%kind==2)then
                    call stage_face(patch,1,object)
                else
                    do side=1,6
                        call stage_face(patch,side,object)
                    end do
                end if
            end associate
        end do
        ! Mesh ink and curves are display colors. With no shaded CAD faces,
        ! keep the ordinary coverage resolve and skip both HDR buffers.
        if(batch_count==0)then
            key%hdr=.false.
            capture=.false.
        end if
        ! The same world index serves shadows, reflections and solid exits.
        if(allocated(cache_lights%output))trace=.true.
        if(interactive)trace=.false.
        if(shadows.or.trace.or.direct_pick)then
            call prepare_rays()
            if(shadows)shade_mesh=associated(visibility).and.btest(rig%sources%receivers,2)
            if(shade_mesh)then
                mesh_light%base=0
                mesh_light%camera=camera
                mesh_light%sources=>rig%sources
                mesh_light%visibility=>visibility
                mesh_light%receiver=4
            end if
        else if(.not.interactive)then
            if(allocated(cache_lights%shadows))deallocate(cache_lights%shadows)
        end if
        call raster_cache%prepare_batches(batch_count,mapped_faces,merge(size(parts),0,s%mesh_shaded))
        if(mapped_faces>0)call bind_visible_textures()
        ! A reduced-resolution frame can still launch many shadow and reflection rays.
        ! Use the same depth and worker scheduling as full detail for these scenes.
        ray_work=associated(visibility)
        threads=viewport_thread_count(max(batch_count,size(parts)),64)
        pixel_step=viewport_raster_step(s,upper-lower)
        extent=1+(upper-lower-1)/pixel_step
        if(batch_count>=64.and.grid_face_count>=parallel_face_count)then
            ! When a reduced frame has more quads than pixels, bin the
            ! batches directly in scene order instead of sorting by depth.
            if(ray_work.or..not.light.or.grid_face_count<product(int(extent,int64)))call order_grid_faces()
        end if
        if(s%mesh_shaded)then
            allocate(mesh_first(size(parts)+1),edges(size(parts)))
            do part=1,size(parts)
                mesh_first(part)=capacity+1
                capacity=capacity+mesh_capacity(s,parts(part))
            end do
            mesh_first(size(parts)+1)=capacity+1
        end if
        allocate(quads(capacity))
        ! Give the event loop a turn between expensive groups. At least
        ! one unfinished job always runs, even if preparation used the budget.
        deadline=0
        first=1
        if(present(pass).and..not.s%display_cache%capturing)then
            call system_clock(now,rate)
            ! Charge the initial projection to this paint. Resumed packets
            ! already own the projected vertices and get a new time slice.
            if(.not.allocated(complete))now=pass%started
            if(rate>0)deadline=now+max(1_int64,rate/merge(12,5,ray_work.or.near_cut))
        end if
        if(shaded>0)then
            ! Keep the vertex colors across packets, but rebind lighting and
            ! texture pointers from the current scene on every paint.
            allocate(shading(shaded))
            if(present(pass))then
                if(allocated(pass%colors))then
                    if(size(pass%colors)==shaded)then
                        do group=1,shaded
                            call move_alloc(pass%colors(group)%rgb,shading(group)%rgb)
                        end do
                    end if
                    deallocate(pass%colors)
                end if
            end if
            ! Translucent surfaces shade their vertices before rasterization.
            ! A layer is allocated only after this first stage has finished.
            slice_colors=.false.
            if(deadline/=0)slice_colors=pass%layer%isNull()
            if(slice_colors)then
                if(.not.allocated(complete))allocate(complete(batch_count),source=batches(:batch_count)%first==0)
                first=findloc(complete,.false.,dim=1)
            else if(present(pass))then
                if(pass%layer%isNull().and.allocated(complete))deallocate(complete)
            end if
            !$omp parallel do if(threads>1.and.grid_face_count+capacity>=parallel_face_count.and.(ray_work.or..not.light)) &
            !$omp num_threads(threads) schedule(dynamic,1) default(none) shared(batch_count,batches,objects) &
            !$omp shared(slice_colors,first,complete,deadline) reduction(+:used)
            do group=1,batch_count
                associate(batch=>batches(group))
                    if(batch%first==0)cycle
                    if(slice_colors)then
                        if(.not.complete(group).and.group>first)then
                            if(time_up(deadline))cycle
                        end if
                        complete(group)=.true.
                    end if
                    associate(patch=>objects(batch%object))
                        if(patch%kind==3)then
                            call shade_batch(group,patch%boundary(:,patch%offset(batch%face-1)+1:patch%offset(batch%face)))
                        else
                            call shade_batch(group,patch%points)
                        end if
                    end associate
                    used=used+(batch%last-batch%first+1)
                end associate
            end do
            !$omp end parallel do
            if(slice_colors)then
                if(.not.all(complete))then
                    call suspend_frame()
                    return
                end if
                deallocate(complete)
            end if
        end if
        mesh_group=batch_count
        if(s%mesh_shaded)then
            allocate(selected_mesh(s%document%mesh_count()))
            do part=1,size(selected_mesh)
                selected_mesh(part)=.not.separate.and.mesh_in_selection(s,part,whole_only=.true.)
            end do
            !$omp parallel do if(threads>1.and.capacity>=parallel_face_count) num_threads(threads) schedule(guided) &
            !$omp default(none) shared(parts,quads,mesh_first,edges,batches,mesh_group,mesh_bounds,camera,s,selected_mesh,selection,width,height,separate) &
            !$omp private(mesh_count,group) reduction(+:used)
            do part=1,size(parts)
                group=mesh_group+part
                batches(group)=face_batch(mesh_first(part),mesh_first(part)-1,mesh_bounds(part)%lower(2),mesh_bounds(part)%upper(2))
                if(mesh_first(part)==mesh_first(part+1))cycle
                mesh_count=0
                associate(piece=>parts(part))
                    call add_mesh_faces(camera,quads(mesh_first(part):mesh_first(part+1)-1),mesh_count,s,piece,part, &
                        selected_mesh(piece%mesh),[width,height], &
                        [mesh_bounds(part)%lower,mesh_bounds(part)%upper])
                    batches(group)%last=mesh_first(part)+mesh_count-1
                    if(mesh_count>0.and..not.allocated(selection(part)%selected))then
                        if(separate.or..not.all(s%canvas_gesture%viewport_mesh_hover(:2)==[piece%mesh,piece%part]))then
                            call index_mesh_edges(piece,quads(mesh_first(part):batches(group)%last),edges(part))
                        end if
                    end if
                    used=used+mesh_count
                end associate
            end do
            !$omp end parallel do
            batch_count=batch_count+size(parts)
        end if

        display_quads=grid_face_count+used
        samples=viewport_sample_count(s)
        has_sections=any([(allocated(parts(part)%section_faces),part=1,size(parts))])
        bias=0.85_dp/camera%scale
        translucent_faces=allocated(shading).or.(size(parts)>0.and.s%mesh_view==mesh_lattice)
        transparent_count=0
        if(translucent_faces)then
            allocate(transparent(used))
            do group=1,batch_count
                do primitive=batches(group)%first,batches(group)%last
                    ! All explicit CAD quads belong to the sorted pass, including mapped opacity.
                    if(batches(group)%object==0)then
                        if(quad_opacity(quads(primitive))>=255)cycle
                    end if
                    transparent_count=transparent_count+1
                    transparent(transparent_count)=primitive
                end do
            end do
            if(transparent_count>0)call sort_face_indices(quads%depth,transparent(:transparent_count),threads)
        end if
        failed=.false.
        unsupported=.false.
        if(present(stages))call system_clock(raster_start)
        ! A quad requires four corner transforms even when it covers few
        ! pixels. Account for this cost in dense fitted views and for extra AA.
        dense=grid_face_count+used>=parallel_raster_work/max(4,samples)
        ! Reducing pixel density leaves the grid and edge traversal work intact.
        if(light)dense=dense.or.batch_count>=parallel_face_count
        parallel=(pixel_step==1.or.grid_face_count+used>=parallel_face_count).and. &
            (product(real(upper-lower,dp))>=parallel_raster_work.or.dense)
        if(ray_work.and.grid_face_count+used>=parallel_face_count)parallel=.true.
        if(present(pass))pass%shaded=batch_count>0.or.used>0
        if(parallel.or.key%hdr.or.ray_work.or.separate)then
            ! Keep the extra multisample storage local to each band, even for small HDR images.
            ! Dense geometry can occupy a small part of a fitted view. Keep
            ! enough bands for all workers even when the frame is short.
            threads=1
            if(parallel)threads=viewport_thread_count(extent(2), &
                merge(16,64,trace.or.shadows.or.samples>4.or.dense))
            band_height=min(max(1,rows_per_band*4/max(4,samples)),1+(extent(2)-1)/(2*threads))
            ! Keep a single expensive band short enough to yield even on a
            ! single worker. Band boundaries do not change sample positions.
            if((ray_work.or.near_cut).and.present(pass))then
                light_samples=0
                if(ray_work.and.associated(rig%sources))light_samples=sum(rig%sources%items%samples)
                band_height=min(band_height,max(1,128/max(16,light_samples)))
            end if
            bands=1+(extent(2)-1)/band_height
            resume=.false.
            if(present(pass))then
                if(allocated(complete).and..not.pass%layer%isNull())then
                    resume=pass%rows==band_height.and.pass%step==pixel_step.and.all(pass%origin==lower).and. &
                        all(extent==[pass%layer%width(),pass%layer%height()])
                    if(.not.resume)call pass%layer%delete()
                end if
            end if
            if(resume)then
                call frame%create(extent,pass%layer)
                unsupported=pass%unsupported
            else
                call frame%create(extent)
                if(allocated(complete))deallocate(complete)
                allocate(complete(bands),source=.false.)
            end if
            if(associated(frame%pixels))then
                if(separate.and..not.resume.and.pixel_step==1)call reserve_depth(pass)
                if(capture)call reserve_radiance(radiance)
                if(bands>=8.and..not.resume)call prepare_band_geometry()
                if(transparent_count>0)call index_transparent_faces()
                if(bands>2.and.size(objects)>=parallel_face_count.and.(has_outlines.or.last_curve>0))call index_ink()
                if(allocated(mesh_first).and.bands>=16.and..not.resume)call index_mesh_faces()
                if(present(stages))allocate(band_ticks(size(stages%bands),bands),source=0_int64)
                if(threads>1.and.(ray_work.or.dense))call order_bands()
                first=1
                if(resume.and.deadline/=0)then
                    do first=1,bands
                        band=first
                        if(allocated(band_order))band=band_order(first)
                        if(.not.complete(band))exit
                    end do
                end if
                !$omp parallel do default(none) schedule(dynamic,1) num_threads(threads) shared(bands,band_height,extent,band_order) &
                !$omp shared(first,complete,deadline) private(band) reduction(.or.:failed,unsupported)
                do job=first,bands
                    band=job
                    if(allocated(band_order))band=band_order(job)
                    if(complete(band))cycle
                    if(deadline/=0.and.job>first)then
                        if(time_up(deadline))cycle
                    end if
                    call paint_band(failed,unsupported,band,[(band-1)*band_height+1,min(band*band_height,extent(2))])
                    complete(band)=.true.
                end do
                !$omp end parallel do
                if(present(pass).and..not.failed)then
                    if(.not.all(complete))then
                        if(present(stages))call finish_raster()
                        call suspend_frame()
                        nullify(frame%pixels)
                        pass%layer=frame%image
                        pass%origin=lower
                        pass%step=pixel_step
                        pass%rows=band_height
                        pass%unsupported=unsupported
                        return
                    end if
                end if
                if(.not.failed)call frame%draw(painter,lower,extent,pixel_step)
            else
                failed=.true.
            end if
            call frame%release()
            cache_lights%unsupported_boundary=unsupported
            if(.not.failed)then
                if(capture)radiance%valid=.true.
                if(present(stages))call finish_raster()
                return
            end if
            ! The single-buffer retry has no published band coverage.
            if(present(pass))then
                if(allocated(pass%visible%depth))deallocate(pass%visible%depth)
            end if
            if(allocated(band_ticks))deallocate(band_ticks)
        end if
        if(present(stages))allocate(band_ticks(size(stages%bands),1))
        call paint_band(failed,unsupported,1)
        cache_lights%unsupported_boundary=unsupported
        if(present(stages))call finish_raster()
    contains
        subroutine reserve_depth(target)
            use forcad_studio_system_memory, only: operation_memory_budget
            type(viewport_pass),intent(inout) :: target
            integer :: status

            if(allocated(target%visible%depth))deallocate(target%visible%depth)
            ! Leave room for the previous publication and a concurrent render.
            if(product(int(extent,int64))>operation_memory_budget()/64/samples)return
            allocate(target%visible%depth(samples,extent(1),extent(2)),stat=status)
            if(status==0)target%visible%origin=lower
        end subroutine

        logical function time_up(limit)
            integer(int64),intent(in) :: limit
            integer(int64) :: clock
            call system_clock(clock)
            time_up=clock>=limit
        end function

        subroutine suspend_frame()
            integer :: i
            if(shaded>0)then
                allocate(pass%colors(shaded))
                do i=1,shaded
                    call move_alloc(shading(i)%rgb,pass%colors(i)%rgb)
                end do
            end if
            call move_alloc(complete,pass%done)
        end subroutine

        subroutine redisplay(cache)
            type(viewport_radiance_t),intent(inout) :: cache
            integer :: row,span(2)

            ! Only an explicit display request reaches this point. Check the physical light
            ! and projection too, since the same lighting editor also moves the source.
            if(.not.same_illumination(cache%light,key))return
            if(any(cache%revisions/=[s%document%document_revision,s%document%mesh_generation]))return
            if(any(cache%projection/=[camera%center,camera%screen,camera%scale,reshape(camera%basis,[9]),camera%distance,camera%near]))return
            if(cache%samples/=viewport_sample_count(s))return
            if(present(stages))call system_clock(raster_start)
            span=shape(cache%linear%pixels)
            call frame%create(span)
            if(associated(frame%pixels))then
                !$omp parallel do default(none) schedule(static) shared(cache,key,frame,span) &
                !$omp if(product(span)>=parallel_raster_work) num_threads(viewport_thread_count(span(2),96))
                do row=1,span(2)
                    call default_raster%display_row(cache%linear%pixels(:,row),key,frame%pixels(:span(1),row))
                end do
                !$omp end parallel do
                call frame%draw(painter,cache%origin,span,cache%step)
                display_quads=cache%display_quads
                cache%reused=.true.
            end if
            call frame%release()
            if(present(stages))then
                call system_clock(raster_end)
                stages%raster=raster_end-raster_start
            end if
        end subroutine redisplay

        subroutine reserve_radiance(cache)
            use forcad_studio_system_memory, only: operation_memory_budget
            type(viewport_radiance_t),intent(inout) :: cache
            integer :: status

            capture=.false.
            if(allocated(cache%linear%pixels))then
                if(any(shape(cache%linear%pixels)/=extent))deallocate(cache%linear%pixels)
            end if
            if(.not.allocated(cache%linear%pixels))then
                ! Optional reuse for exposure changes. Rendering still works in bands.
                if(product(int(extent,int64))>operation_memory_budget()/4/(storage_size(cache%linear%pixels)/8))return
                allocate(cache%linear%pixels(extent(1),extent(2)),stat=status)
                if(status/=0)return
            end if
            cache%light=s%document%scene%light
            cache%revisions=[s%document%document_revision,s%document%mesh_generation]
            cache%projection=[camera%center,camera%screen,camera%scale,reshape(camera%basis,[9]),camera%distance,camera%near]
            cache%origin=lower
            cache%step=pixel_step
            cache%samples=samples
            cache%display_quads=display_quads
            capture=.true.
        end subroutine reserve_radiance

        subroutine index_mesh_faces()
            integer :: group,primitive,base,n,status
            integer,allocatable :: span(:,:)
            real(dp) :: points(3,4),height_px

            base=mesh_first(1)-1
            n=size(quads)-base
            if(n<parallel_face_count.or.n>4_int64*used)return
            allocate(span(2,n),stat=status)
            if(status/=0)return
            span(1,:)=1
            span(2,:)=0
            height_px=real(band_height,dp)*pixel_step
            do group=mesh_group+1,batch_count
                if(parts(group-mesh_group)%overlay)cycle
                if(deadline/=0)then
                    if(time_up(deadline))return
                end if
                do primitive=batches(group)%first,batches(group)%last
                    if(translucent_faces)then
                        if(quad_opacity(quads(primitive))<255)cycle
                    end if
                    call quad_points(quads(primitive),points)
                    if(camera%is_visible(maxval(points(3,:))))then
                        span(:,primitive-base)=band_span(minval(points(2,:)),maxval(points(2,:)),lower(2),height_px,bands)
                    else
                        ! Keep all candidates when a perspective edge crosses the near plane.
                        span(:,primitive-base)=[1,bands]
                    end if
                end do
            end do
            call build_band_list(span,bands,mesh_bands)
        end subroutine index_mesh_faces

        ! Reuse the bounded candidate lists for CAD strokes. Preserve catalog
        ! order for translucent lines and the exact per-band tests at the edges.
        subroutine index_ink()
            integer,allocatable :: span(:,:)
            integer :: i,status
            real(dp) :: margin,height_px

            allocate(span(2,size(objects)),stat=status)
            if(status/=0)return
            margin=max(cad_margin,0.5_dp*pixel_step+1)
            height_px=real(band_height,dp)*pixel_step
            do i=1,size(objects)
                span(:,i)=[1,0]
                if(.not.cad_fill(i))cycle
                if(.not.has_outlines.and.objects(i)%kind/=1)cycle
                span(:,i)=band_span(patch_y(1,i)-margin,patch_y(2,i)+margin,lower(2),height_px,bands)
            end do
            call build_band_list(span,bands,ink_bands)
        end subroutine

        subroutine order_bands()
            ! Start dense bands first. Count the projected faces that span
            ! each band without touching their samples or changing draw order.
            integer :: first,last,i,status
            integer,allocatable :: span(:,:)
            real(dp) :: cost(bands+1),height_px
            height_px=real(band_height,dp)*pixel_step
            allocate(band_order(bands))
            cost=0
            ! Keep a bounded, stable list of opaque candidates per band. A
            ! scene of tall overlapping faces can use the original linear scan.
            if(mesh_group>=parallel_face_count.and.bands>2)then
                allocate(span(2,mesh_group),stat=status)
                if(status==0)then
                    span(1,:)=1
                    span(2,:)=0
                end if
            end if
            do i=1,batch_count
                if(batches(i)%ymin>batches(i)%ymax)cycle
                associate(range=>band_span(batches(i)%ymin,batches(i)%ymax,lower(2),height_px,bands))
                    first=range(1)
                    last=range(2)
                end associate
                if(allocated(span).and.i<=mesh_group.and.batches(i)%first==0)span(:,i)=[first,last]
                cost(first)=cost(first)-1
                cost(last+1)=cost(last+1)+1
            end do
            do i=1,bands
                band_order(i)=i
                cost(i+1)=cost(i+1)+cost(i)
            end do
            call sort_depth_indices(cost,band_order,1,bands)
            if(.not.allocated(span))return
            call build_band_list(span,bands,opaque_bands,face_order)
        end subroutine

        subroutine finish_raster()
            call system_clock(raster_end)
            stages%raster=raster_end-raster_start
            stages%bands=sum(band_ticks,dim=2)
        end subroutine finish_raster

        subroutine paint_band(failed,issue,index,rows)
            logical,intent(inout) :: failed,issue
            integer,intent(in) :: index
            integer,optional,intent(in) :: rows(2)
            type(viewport_depth_t) :: buffer
            integer(int64) :: ticks(5)
            integer :: i,primitive,y,begin,finish,position
            real(dp) :: ymin,ymax

            if(present(stages))call system_clock(ticks(1))
            call buffer%initialize(upper(1)-lower(1),upper(2)-lower(2),lower(1),lower(2), &
                pixel_step=pixel_step,rows=rows,sample_count=samples,display=key,camera=camera)
            if(.not.buffer%is_ready())then
                failed=.true.
                return
            end if
            if(present(rows))then
                call buffer%cover_full_frame()
                ymin=lower(2)+(rows(1)-1)*real(pixel_step,dp)
                ymax=lower(2)+rows(2)*real(pixel_step,dp)
            end if
            if(present(stages))then
                call system_clock(ticks(2))
                call paint_opaque_faces(buffer,rows,band_ticks(5:6,index))
            else
                call paint_opaque_faces(buffer,rows)
            end if
            if(s%mesh_shaded.and.has_sections)call draw_sections(.false.,buffer,rows)
            if(field_lines)call draw_field_segments(buffer,rows)
            if(separate.and.present(rows))then
                if(allocated(pass%visible%depth))call buffer%save_depth(pass%visible%depth(:,:,rows(1):rows(2)))
            end if
            begin=1
            finish=last_curve
            if(last_curve>0.and.allocated(ink_bands%items))then
                begin=ink_bands%start(index)
                finish=ink_bands%start(index+1)-1
            end if
            do position=begin,finish
                i=position
                if(allocated(ink_bands%items))i=ink_bands%items(position)
                if(i>last_curve)exit
                if(.not.cad_fill(i).or.objects(i)%kind/=1)cycle
                if(present(rows))then
                    if(patch_y(2,i)<ymin-cad_margin.or.patch_y(1,i)>ymax+cad_margin)cycle
                end if
                call draw_patch_lines(s,objects(i),0.0_dp,camera,0,buffer,rows,plain=separate)
            end do
            begin=1
            finish=transparent_count
            if(present(rows).and.allocated(transparent_bands%items))then
                begin=transparent_bands%start(index)
                finish=transparent_bands%start(index+1)-1
            end if
            do position=begin,finish
                i=position
                if(present(rows).and.allocated(transparent_bands%items))i=transparent_bands%items(position)
                if(present(rows).and.allocated(transparent_y))then
                    if(transparent_y(2,i)<ymin.or.transparent_y(1,i)>ymax)cycle
                end if
                primitive=transparent(i)
                call paint_quad_fill(buffer,quads(primitive),quad_opacity(quads(primitive)),rows)
            end do
            issue=issue.or.buffer%unsupported_boundary
            if(present(stages))call system_clock(ticks(3))
            if(allocated(mesh_first))call paint_mesh_edge_band(buffer,rows)
            if(has_sections)call draw_sections(.true.,buffer,rows)
            if(has_outlines)call paint_patch_edges(buffer,index,rows)
            if(present(stages))call system_clock(ticks(4))
            if(present(rows))then
                if(capture)then
                    do y=rows(1),rows(2)
                        call buffer%resolve_row(y-rows(1)+1,frame%pixels(:extent(1),y),linear=radiance%linear%pixels(:,y))
                    end do
                else
                    do y=rows(1),rows(2)
                        call buffer%resolve_row(y-rows(1)+1,frame%pixels(:extent(1),y))
                    end do
                end if
            else
                call buffer%paint(painter)
            end if
            if(present(stages))then
                call system_clock(ticks(5))
                ! Each worker owns a column. Grid coverage and shading are subsets of face time.
                band_ticks(:4,index)=ticks(2:)-ticks(:4)
            end if
        end subroutine paint_band

        subroutine order_grid_faces()
            real(dp),allocatable :: depths(:)
            integer :: i

            allocate(depths(batch_count),face_order(batch_count))
            do i=1,batch_count
                associate(b=>patch_bounds(batches(i)%face,batches(i)%object))
                    depths(i)=-0.5_dp*b%near-0.5_dp*b%far
                end associate
                face_order(i)=i
            end do
            call sort_face_indices(depths,face_order,threads)
        end subroutine order_grid_faces

        subroutine paint_opaque_faces(buffer,rows,grid_ticks)
            integer(int64),optional,intent(out) :: grid_ticks(2)
            type(viewport_depth_t),intent(inout) :: buffer
            integer,optional,intent(in) :: rows(2)
            type(raster_t) :: band
            integer :: group,index,i,grids,begin,finish,row
            logical :: indexed

            if(present(grid_ticks))grid_ticks=0
            grids=mesh_group
            if(allocated(face_order))then
                call buffer%prepare_order(band%order,rows,merge(grids,0,associated(visibility)))
            end if
            indexed=present(rows).and.allocated(opaque_bands%items).and.(allocated(band%order).or..not.allocated(face_order))
            begin=1
            finish=grids
            if(indexed)then
                row=1+(rows(1)-1)/band_height
                begin=opaque_bands%start(row)
                finish=opaque_bands%start(row+1)-1
            end if
            do i=begin,finish
                group=i
                if(indexed)then
                    group=opaque_bands%items(i)
                else if(allocated(band%order))then
                    group=face_order(i)
                end if
                if(allocated(band%order))band%order%index=group
                associate(batch=>batches(group))
                    if(batch%first/=0)cycle
                    if(present(rows))then
                        if(outside_band(batch,rows,0.0_dp))cycle
                    end if
                    associate(b=>patch_bounds(batch%face,batch%object))
                        if(buffer%bounds_occluded([b%lower,b%far],[b%upper,b%near],rows))cycle
                    end associate
                    call paint_grid(buffer,batch,band,rows,grid_ticks)
                end associate
            end do
            if(allocated(band%order).and.associated(visibility))then
                ! Finish opaque CAD before mesh ink and the sorted transparency pass.
                call default_raster%group_visible_samples(band%order)
                do group=1,grids
                    if(.not.band%order%pending(group))cycle
                    band%order%index=group
                    call paint_grid(buffer,batches(group),band,rows,grid_ticks)
                end do
            end if
            if(present(rows).and.allocated(mesh_bands%items))then
                row=1+(rows(1)-1)/band_height
                do i=mesh_bands%start(row),mesh_bands%start(row+1)-1
                    index=mesh_first(1)-1+mesh_bands%items(i)
                    group=grids+quads(index)%mesh_part
                    if(outside_band(batches(group),rows,0.0_dp))cycle
                    call paint_quad_fill(buffer,quads(index),255,rows)
                end do
                return
            end if
            do group=grids+1,batch_count
                ! Overlay edges share the CAD depth buffer without repainting its faces.
                if(parts(group-grids)%overlay)cycle
                if(present(rows))then
                    if(outside_band(batches(group),rows,0.0_dp))cycle
                end if
                do index=batches(group)%first,batches(group)%last
                    if(translucent_faces)then
                        if(quad_opacity(quads(index))<255)cycle
                    end if
                    call paint_quad_fill(buffer,quads(index),255,rows)
                end do
            end do
        end subroutine paint_opaque_faces

        function batch_lighting(batch) result(lighting)
            type(face_batch),intent(in) :: batch
            type(render_context) :: lighting

            associate(patch=>objects(batch%object))
                lighting=face_lighting(s,patch,batch%face,camera,key,rig,visibility,raster_cache%is_mapped(batch%slot),separate)
                lighting%detail=>batch%detail
                lighting%scene=>tracer
                lighting%object=patch%variant
            end associate
        end function batch_lighting

        ! Local to these projected arrays and this lighting snapshot. Avoid the
        ! prepass for short runs, narrow grids and already partly drawn frames.
        subroutine prepare_band_geometry()
            integer :: i,strides(3),dim
            real(dp) :: minimum_span
            type(render_context) :: lighting

            minimum_span=4.0_dp*band_height*pixel_step
            do i=1,mesh_group
                associate(batch=>batches(i))
                    if(batch%first/=0.or..not.default_raster%can_prepare_grid(batch%width))cycle
                    if(batch%ymax-batch%ymin<minimum_span)cycle
                    if(deadline/=0)then
                        if(time_up(deadline))return
                    end if
                    lighting=batch_lighting(batch)
                    associate(patch=>objects(batch%object))
                        if(patch%kind==2)then
                            call raster_cache%prepare_grid(batch%slot,patch%points,batch%width,lighting)
                        else
                            call raster_cache%prepare_grid(batch%slot, &
                                patch%boundary(:,patch%offset(batch%face-1)+1:patch%offset(batch%face)),batch%width,lighting)
                        end if
                    end associate
                end associate
            end do
            if(.not.allocated(edges))return
            do i=1,size(edges)
                if(.not.allocated(edges(i)%uses))cycle
                associate(batch=>batches(mesh_group+i),piece=>parts(i))
                    if(batch%ymax-batch%ymin<minimum_span)cycle
                    if(deadline/=0)then
                        if(time_up(deadline))return
                    end if
                    dim=size(edges(i)%uses,1)
                    strides=[1,piece%counts(1),product(piece%counts(:2))]
                    call raster_cache%prepare_edges(i,piece%points,edges(i)%uses,strides(:dim),edges(i)%targets)
                end associate
            end do
        end subroutine prepare_band_geometry

        subroutine paint_grid(buffer,batch,band,rows,grid_ticks)
            type(viewport_depth_t),intent(inout) :: buffer
            type(face_batch),intent(in) :: batch
            type(raster_t),intent(inout) :: band
            integer,optional,intent(in) :: rows(2)
            integer(int64),optional,intent(inout) :: grid_ticks(2)
            type(render_context) :: lighting

            associate(patch=>objects(batch%object))
                lighting=batch_lighting(batch)
                if(patch%kind==2)then
                    call buffer%draw_grid(patch%points,batch%width,rows,band%order,lighting, &
                        images=s%document%scene%textures%items,ticks=grid_ticks,workspace=raster_cache,batch=batch%slot)
                else
                    call buffer%draw_grid(patch%boundary(:,patch%offset(batch%face-1)+1:patch%offset(batch%face)), &
                        batch%width,rows,band%order,lighting, &
                        images=s%document%scene%textures%items,ticks=grid_ticks,workspace=raster_cache,batch=batch%slot)
                end if
            end associate
        end subroutine paint_grid

        logical function outside_band(group,rows,margin) result(outside)
            type(face_batch),intent(in) :: group
            integer,intent(in) :: rows(2)
            real(dp),intent(in) :: margin

            outside=group%ymax+margin<lower(2)+(rows(1)-1)*real(pixel_step,dp).or. &
                    group%ymin-margin>lower(2)+rows(2)*real(pixel_step,dp)
        end function outside_band

        subroutine paint_patch_edges(buffer,band_index,rows)
            type(viewport_depth_t),intent(inout) :: buffer
            integer,intent(in) :: band_index
            integer,optional,intent(in) :: rows(2)
            integer :: index,suppressed,position,begin,finish,side
            type(screen_bounds) :: box
            real(dp) :: ymin,ymax,margin

            margin=max(cad_margin,0.5_dp*pixel_step+1)
            if(present(rows))then
                ymin=lower(2)+(rows(1)-1)*real(pixel_step,dp)-margin
                ymax=lower(2)+rows(2)*real(pixel_step,dp)+margin
            end if
            begin=1
            finish=size(objects)
            if(allocated(ink_bands%items))then
                begin=ink_bands%start(band_index)
                finish=ink_bands%start(band_index+1)-1
            end if
            do position=begin,finish
                index=position
                if(allocated(ink_bands%items))index=ink_bands%items(position)
                ! Check the compact bounds before loading a projected patch.
                if(present(rows))then
                    if(patch_y(2,index)<ymin.or.patch_y(1,index)>ymax)cycle
                end if
                if(.not.cad_fill(index).or.objects(index)%kind==1)cycle
                ! Include the widest possible stroke and depth bias. Volume
                ! edges use the six boundary grids. Feature markers may use
                ! the separate control grid, so leave those to the exact test.
                suppressed=0
                box=patch_bounds(1,index)
                if(objects(index)%kind==2)then
                    if(objects(index)%variant>0.and.allocated(smooth_edges))suppressed=smooth_edges(objects(index)%variant)
                else if(objects(index)%feature==0.and.all(objects(index)%selected_features==0).and. &
                        s%canvas_gesture%viewport_hover(3)/=pick_vertex)then
                    do side=2,6
                        associate(b=>patch_bounds(side,index))
                            box%lower=min(box%lower,b%lower)
                            box%upper=max(box%upper,b%upper)
                            box%far=min(box%far,b%far)
                            box%near=max(box%near,b%near)
                        end associate
                    end do
                else
                    call draw_patch_lines(s,objects(index),bias,camera,suppressed,buffer,rows,plain=separate)
                    cycle
                end if
                if(buffer%bounds_occluded([box%lower-margin,box%far],[box%upper+margin,box%near+bias],rows))cycle
                call draw_patch_lines(s,objects(index),bias,camera,suppressed,buffer,rows,bounds=box,plain=separate)
            end do
        end subroutine paint_patch_edges

        subroutine draw_field_segments(buffer,rows)
            type(viewport_depth_t),intent(inout) :: buffer
            integer,optional,intent(in) :: rows(2)
            integer :: part,cell,vertices(2)

            do part=1,size(parts)
                if (.not.parts(part)%field) cycle
                if (present(rows)) then
                    if (outside_band(batches(mesh_group+part),rows,mesh_margin)) cycle
                end if
                associate (piece=>parts(part))
                    associate (cells=>s%document%meshes(piece%mesh)%parts(piece%part)%cells)
                        do cell=1,size(cells,1)
                            vertices=cells(cell,:)
                            call draw_field(buffer,piece,piece%points(:,vertices),cell,rows,vertices)
                        end do
                    end associate
                end associate
            end do
        end subroutine draw_field_segments

        ! Face vertices may index the compact exterior cache. Recover the
        ! original part-local numbering before fetching the nodal samples.
        subroutine draw_field(buffer,piece,points,cell,rows,vertices,section)
            type(viewport_depth_t),intent(inout) :: buffer
            type(projected_mesh_part),intent(in) :: piece
            real(dp),intent(in) :: points(:,:)
            integer,intent(in) :: cell
            integer,optional,intent(in) :: rows(2),vertices(:),section
            real(dp) :: limits(2)

            associate (field=>s%document%field_view,data=>s%document%field_view%parts(piece%part)%values)
                limits=[field%lower,field%upper]
                if (field%cell) then
                    call buffer%field(points,data(cell:cell),limits,field%colors,rows,field_width)
                else if (present(section)) then
                    call buffer%field(points,piece%section_values(:size(points,2),section),limits,field%colors,rows)
                else if (piece%exterior) then
                    associate (nodes=>s%display_cache%meshes(piece%mesh)%parts(piece%part)%nodes)
                        call buffer%field(points,data(nodes(vertices)),limits,field%colors,rows)
                    end associate
                else
                    call buffer%field(points,data(vertices),limits,field%colors,rows,field_width)
                end if
            end associate
        end subroutine draw_field

        subroutine paint_mesh_edge_band(buffer,rows)
            type(viewport_depth_t),intent(inout) :: buffer
            integer,optional,intent(in) :: rows(2)
            integer :: piece,group

            do piece=1,size(parts)
                group=mesh_group+piece
                if(batches(group)%first>batches(group)%last)cycle
                if(present(rows))then
                    if(outside_band(batches(group),rows,max(mesh_margin,2.0_dp*pixel_step)))cycle
                end if
                call paint_mesh_edges(buffer,piece,batches(group)%first,batches(group)%last,rows)
            end do
        end subroutine paint_mesh_edge_band

        subroutine paint_mesh_edges(buffer,part,first,last,rows)
            type(viewport_depth_t),intent(inout) :: buffer
            integer,intent(in) :: part,first,last
            integer,optional,intent(in) :: rows(2)
            integer :: index,dim,strides(3)
            real(dp) :: ink(3),thickness,offset

            associate(piece=>parts(part))
                if(allocated(edges(part)%uses))then
                    dim=s%document%meshes(piece%mesh)%kind
                    strides=[1,piece%counts(1),product(piece%counts(:2))]
                    if(shared_mesh_opacity(1)==0)return
                    call mesh_edge_style(piece,ink,thickness,offset)
                    call buffer%grid_edges(piece%points,edges(part)%uses,strides(:dim),ink,shared_mesh_opacity, &
                        thickness,offset,rows,edges(part)%targets,raster_cache,part)
                    return
                end if
                do index=first,last
                    call paint_mesh_quad_edges(buffer,quads(index),rows)
                end do
            end associate
        end subroutine paint_mesh_edges

        pure subroutine mesh_edge_style(piece,ink,width,offset)
            type(projected_mesh_part),intent(in) :: piece
            real(dp),intent(out) :: ink(3),width
            real(dp),optional,intent(out) :: offset
            logical :: dark_ink

            dark_ink=piece%source_rgb(1)>=0
            ! Contrast the grid with the underlying material's luma.
            if(piece%overlay)dark_ink=dot_product(piece%source_rgb,[299,587,114])>=120000
            ! Mesh chords and the sampled CAD skin differ slightly on bends.
            if(present(offset))offset=merge(2.5_dp/camera%scale,bias,piece%overlay)
            ink=merge(dark_mesh_ink,mesh_ink,dark_ink)
            if(s%options%value(opt_mesh_color)>=0)ink=s%options%rgb(opt_mesh_color)
            width=merge(0.65_dp,0.85_dp,dark_ink)*s%options%value(opt_mesh_width)
        end subroutine

        ! Build once for all raster bands. Selection still draws individual cell outlines.
        subroutine index_mesh_edges(piece,faces,table)
            type(projected_mesh_part),intent(in) :: piece
            type(screen_quad),intent(in) :: faces(:)
            type(mesh_edge_index),intent(out) :: table
            integer :: strides(3),dim,nodes,axis,node,index,edge,first,last,status,distance

            dim=s%document%meshes(piece%mesh)%kind
            strides=[1,piece%counts(1),product(piece%counts(:2))]
            nodes=size(piece%points,2)
            allocate(table%uses(dim,nodes),stat=status)
            if(status/=0)return
            if(piece%exterior)then
                allocate(table%targets(dim,nodes),stat=status)
                if(status/=0)then
                    deallocate(table%uses)
                    return
                end if
            end if
            table%uses=0_int8
            do index=1,size(faces)
                do edge=1,4
                    first=faces(index)%vertices(edge)
                    last=faces(index)%vertices(mod(edge,4)+1)
                    distance=abs(last-first)
                    if(piece%exterior)then
                        associate(ids=>s%display_cache%meshes(piece%mesh)%parts(piece%part)%nodes)
                            distance=abs(ids(last)-ids(first))
                        end associate
                    end if
                    axis=findloc(strides(:dim),distance,dim=1)
                    if(axis==0)then
                        deallocate(table%uses)
                        return
                    end if
                    node=min(first,last)
                    if(piece%exterior)table%targets(axis,node)=max(first,last)
                    table%uses(axis,node)=min(4_int8,table%uses(axis,node)+1_int8)
                end do
            end do
        end subroutine

        subroutine stage_face(patch,face,object_index)
            type(projected_patch),intent(in) :: patch
            integer,intent(in) :: face,object_index
            integer :: axes(2),face_counts(2),first,alpha,id,image

            alpha=255
            if(.not.patch%opaque)alpha=face_opacity(patch,face)
            if(alpha==0)return
            call projected_face_axes(patch,face,axes,face_counts)
            if(any(face_counts<2))return
            associate(bounds=>patch_bounds(face,object_index))
                if(any(bounds%upper<0.0_dp).or.any(bounds%lower>[width,height]))return
                if(.not.camera%is_visible(bounds%near))near_cut=.true.
            end associate
            id=face_material(s,patch,face)
            first=0
            if(alpha==255.and..not.maps_opacity(s,id))then
                grid_face_count=grid_face_count+product(int(face_counts-1,int64))
            else
                ! Reserve disjoint ranges in draw order. Workers populate and
                ! shade these faces together, clipping within their own range.
                first=capacity+1
                capacity=capacity+product(face_counts-1)
                if(.not.allocated(shade_index))allocate(shade_index(6,size(objects)))
                shaded=shaded+1
                shade_index(face,object_index)=shaded
            end if
            batch_count=batch_count+1
            associate(bounds=>patch_bounds(face,object_index))
                batches(batch_count)=face_batch(first,first-1,bounds%lower(2),bounds%upper(2))
            end associate
            batches(batch_count)%slot=batch_count
            batches(batch_count)%object=object_index
            batches(batch_count)%face=face
            batches(batch_count)%width=face_counts(1)
            batches(batch_count)%opacity=alpha

            if(id==0)return
            associate(finish=>s%document%scene%library%items(id))
                if(finish%detail%is_active())then
                    ! Raster workers share a frame-local snapshot, allocated only for visible detail.
                    if(.not.allocated(frame_details))then
                        allocate(frame_details(size(s%document%scene%library%items)))
                        frame_details(:)=s%document%scene%library%items%detail
                    end if
                    batches(batch_count)%detail=>frame_details(id)
                    trace=trace.or.finish%detail%uses_rays()
                end if
                image=finish%texture
            end associate
            if(.not.texture_exists(s%document%scene%textures,image))return
            batches(batch_count)%material=id
            mapped_faces=mapped_faces+1
        end subroutine stage_face

        subroutine prepare_rays()
            if(.not.allocated(cache_lights%shadows))allocate(cache_lights%shadows)
            call prepare_visibility(s,cache_lights%shadows,shadow_ready,cache_lights%visibility_warning, &
                background=cache_lights%background)
            if(shadow_ready)then
                if(shadows.or.trace)visibility=>cache_lights%shadows%index
                if(allocated(cache_lights%output))then
                    associate(job=>cache_lights%output)
                        if(allocated(job%scene))deallocate(job%scene)
                        allocate(job%scene)
                        scene=>cache_lights%output%scene
                        job%camera=camera
                        job%key=s%document%scene%light
                        ! Include finishes outside the camera. They may illuminate visible faces.
                        if(.not.allocated(frame_details).and.allocated(s%document%scene%library%items))then
                            frame_details=s%document%scene%library%items%detail
                        end if
                    end associate
                end if
                if(trace)call prepare_ray_scene(shadow_ready)
                if(capture.and.trace.and.shadow_ready)then
                    call scene%freeze(shadow_ready)
                    if(.not.shadow_ready)cache_lights%visibility_warning='Could not prepare trace materials.'
                end if
                if(trace.and.shadow_ready)tracer=>scene
            end if
            if(.not.shadow_ready)capture=.false.
        end subroutine

        ! The geometry index survives appearance edits. Rebuild only this small
        ! lookup of current finishes, including objects outside the camera frustum.
        subroutine prepare_ray_scene(ok)
            logical,intent(out) :: ok
            integer :: i,j,id,kind,variant,maps,slot,axis,counts(2)
            real(dp) :: rgb(3),metallic,roughness
            type(studio_material) :: value
            type(frame_t) :: placement
            logical :: valid

            associate(src=>cache_lights%shadows%sources)
                call scene%prepare_materials(src%patches(:src%count)%kind,src%patches(:src%count)%variant, &
                    ok,src%meshes,mesh_ink)
                if(.not.ok)then
                    cache_lights%visibility_warning='Could not prepare ray materials. Free memory or hide objects.'
                    return
                end if
                if(allocated(frame_details))call scene%take_details(frame_details)
                maps=0
                do i=1,src%count
                    kind=src%patches(i)%kind
                    variant=src%patches(i)%variant
                    do j=1,merge(6,1,kind==3)
                        value=effective_material(s%document%scene,kind,variant,j)
                        id=effective_material_id(s%document%scene,kind,variant,j)
                        slot=0
                        rgb=real(default_material_rgb(:,kind),dp)
                        if(id>0)then
                            if(s%document%scene%library%items(id)%texture>0)then
                                maps=maps+1
                                slot=maps
                                rgb=255
                            end if
                        end if
                        if(all(value%rgb>=0))rgb=real(value%rgb,dp)
                        roughness=merge(value%roughness*0.01_dp,0.5_dp,value%roughness>=0)
                        metallic=max(0.0_dp,value%metallic*0.01_dp)
                        call scene%set_material(kind,variant,j,rgb,ok,id,slot,metallic,roughness,real(value%opacity,dp)/255)
                        if(.not.ok)then
                            cache_lights%visibility_warning='Invalid ray material. Check the finish settings.'
                            return
                        end if
                    end do
                end do
                if(maps==0)return
                do i=1,src%count
                    kind=src%patches(i)%kind
                    variant=src%patches(i)%variant
                    if(variant==0)cycle
                    do j=1,merge(6,1,kind==3)
                        id=scene%mapped_material(kind,variant,j)
                        if(id==0)cycle
                        call material_placement(id,kind,variant,placement,valid)
                        if(.not.valid)cycle
                        axis=merge((j+1)/2,3,kind==3)
                        counts=src%patches(i)%counts([mod(axis,3)+1,mod(axis+1,3)+1])
                        associate(f=>s%document%scene%library%items(id))
                            call scene%bind_texture(kind,variant,j,f%texture,f%mapping,counts,ok,placement, &
                                f%field/=''.or.f%encoded_field)
                            if(.not.ok)then
                                cache_lights%visibility_warning='Could not prepare ray texture bindings.'
                                return
                            end if
                        end associate
                    end do
                end do
            end associate
        end subroutine

        ! Storage scales with visible textured faces. Bands share read-only mappings and pixels.
        subroutine bind_visible_textures()
            integer :: i,next,axes(2),face_counts(2)
            type(render_context) :: lighting
            type(frame_t) :: placement
            logical :: valid

            next=0
            do i=1,batch_count
                associate(batch=>batches(i))
                    if(batch%material==0)cycle
                    associate(patch=>objects(batch%object),finish=>s%document%scene%library%items(batch%material))
                        call material_placement(batch%material,patch%kind,patch%variant,placement,valid)
                        if(.not.valid)cycle
                        next=next+1
                        call projected_face_axes(patch,batch%face,axes,face_counts)
                        lighting=face_lighting(s,patch,batch%face,camera,key,rig,visibility,.true.,separate)
                        call raster_cache%bind_grid(batch%slot,next,finish%texture,finish%mapping,face_counts, &
                            patch%source_counts(axes),camera,lighting%amount*lighting%tint,merge(batch%face,5,patch%kind==3), &
                            placement,finish%field/=''.or.finish%encoded_field)
                    end associate
                end associate
            end do
        end subroutine bind_visible_textures

        subroutine material_placement(id,kind,variant,placement,valid)
            integer,intent(in) :: id,kind,variant
            type(frame_t),intent(out) :: placement
            logical,intent(out) :: valid
            integer :: status

            valid=.false.
            associate(f=>s%document%scene%library%items(id))
                if(f%anchor(1)>0)then
                    if(.not.allocated(shared))then
                        allocate(shared(size(s%document%scene%library%items)),stat=status)
                        if(status/=0)return
                    end if
                    associate(entry=>shared(id))
                        if(.not.entry%ready)then
                            entry%ready=.true.
                            call resolve_placement(f%anchor,entry%frame,entry%valid)
                        end if
                        valid=entry%valid
                        placement=entry%frame
                    end associate
                else if(f%mapping%patch_local)then
                    if(any(last_anchor/=[kind,variant]))then
                        last_anchor=[kind,variant]
                        call resolve_placement(last_anchor,local%frame,local%valid)
                    end if
                    valid=local%valid
                    placement=local%frame
                else
                    valid=.true.
                end if
            end associate
        end subroutine

        subroutine resolve_placement(anchor,placement,valid)
            integer,intent(in) :: anchor(2)
            logical :: moving
            type(frame_t),intent(out) :: placement
            logical,intent(out) :: valid
            moving=.false.
            if(transform_drag_matches(s).and.s%transform_drag%kind==anchor(1))moving=any(s%transform_drag%variants==anchor(2))
            if(moving)then
                call texture_anchor_frame(s%document%scene,s%document%patches,anchor,placement,valid,s%transform_drag%linear)
                if(valid)placement%origin=preview_transform(s%transform_drag,placement%origin)
            else
                call texture_anchor_frame(s%document%scene,s%document%patches,anchor,placement,valid)
            end if
        end subroutine

        subroutine shade_batch(index,points)
            integer,intent(in) :: index
            real(dp),contiguous,intent(in) :: points(:,:)
            integer :: patch_id,face,axes(2),face_counts(2),first,n
            type(render_context) :: lighting

            patch_id=batches(index)%object
            face=batches(index)%face
            associate(patch=>objects(patch_id),colors=>shading(shade_index(face,patch_id)))
                call projected_face_axes(patch,face,axes,face_counts)
                first=batches(index)%first
                n=0
                call append_face(camera,quads(first:first+product(face_counts-1)-1),n,points,face_counts, &
                    [width,height],face,patch_id,patch%selected)
                batches(index)%last=first-1+n
                if(n==0)return
                colors%opacity=batches(index)%opacity
                colors%batch=index
                lighting=batch_lighting(batches(index))
                if((key%hdr.and.lighting%amount>0).or.associated(lighting%detail))colors%overlay=lighting
                if(allocated(colors%rgb))then
                    if(size(colors%rgb,2)/=product(face_counts))deallocate(colors%rgb)
                end if
                if(.not.allocated(colors%rgb))call default_raster%shade_grid_colors(points,face_counts,lighting,colors%rgb)
            end associate
        end subroutine shade_batch

        integer function quad_opacity(quad) result(opacity)
            type(screen_quad),intent(in) :: quad
            logical :: picked

            if(quad%mesh_part==0)then
                opacity=shading(shade_index(quad%face,quad%object))%opacity
            else
                associate(piece=>parts(quad%mesh_part))
                    picked=cell_selected(selection,quad%mesh_part,quad%mesh_cell)
                    opacity=255
                    if(.not.piece%field.and.s%document%meshes(piece%mesh)%kind==3.and.s%mesh_view==mesh_lattice.and..not.picked)opacity=130
                end associate
            end if
        end function quad_opacity

        subroutine index_transparent_faces()
            integer :: i,status
            integer,allocatable :: span(:,:)
            real(dp) :: points(3,4),bounds(4),height_px

            allocate(transparent_y(2,transparent_count),stat=status)
            if(status/=0)return
            !$omp parallel do default(none) schedule(static) if(transparent_count>=parallel_face_count) num_threads(threads) &
            !$omp shared(transparent_y,transparent_count,quads,transparent,camera) private(points,bounds)
            do i=1,transparent_count
                call quad_points(quads(transparent(i)),points)
                if(camera%distance>0.and..not.camera%is_visible(maxval(points(3,:))))then
                    bounds=camera%projected_bounds(points)
                    transparent_y(:,i)=bounds([2,4])
                else
                    transparent_y(:,i)=[minval(points(2,:)),maxval(points(2,:))]
                end if
            end do
            !$omp end parallel do
            ! Store positions in the global depth sort. Equal-depth surfaces and
            ! shared edges must reach each band in exactly the original order.
            if(transparent_count<parallel_face_count.or.bands<16.or.resume)return
            allocate(span(2,transparent_count),stat=status)
            if(status/=0)return
            height_px=real(band_height,dp)*pixel_step
            do i=1,transparent_count
                span(:,i)=band_span(transparent_y(1,i),transparent_y(2,i),lower(2),height_px,bands)
            end do
            call build_band_list(span,bands,transparent_bands)
        end subroutine index_transparent_faces

        subroutine quad_points(quad,points)
            type(screen_quad),intent(in) :: quad
            real(dp),intent(out) :: points(3,4)

            if(quad%mesh_part==0)then
                associate(patch=>objects(quad%object))
                    if(patch%kind==3)then
                        points=patch%boundary(:,patch%offset(quad%face-1)+quad%vertices)
                    else
                        points=patch%points(:,quad%vertices)
                    end if
                end associate
            else
                points=parts(quad%mesh_part)%points(:,quad%vertices)
            end if
        end subroutine quad_points

        subroutine paint_quad_fill(buffer,quad,opacity,rows)
            type(viewport_depth_t),intent(inout) :: buffer
            type(screen_quad),intent(in) :: quad
            integer,intent(in) :: opacity
            integer,optional,intent(in) :: rows(2)
            real(dp) :: points(3,4),rgb(3,4)
            type(QColor) :: color
            logical :: picked,screen_bounds_valid

            call quad_points(quad,points)
            screen_bounds_valid=.true.
            if(camera%distance>0)screen_bounds_valid=camera%is_visible(maxval(points(3,:)))
            if(present(rows).and.screen_bounds_valid)then
                if(maxval(points(2,:))<lower(2)+(rows(1)-1)*real(pixel_step,dp).or. &
                    minval(points(2,:))>lower(2)+rows(2)*real(pixel_step,dp))return
            end if

            if(.not.light.and.screen_bounds_valid)then
                if(.not.buffer%may_cover(points))return
            end if
            if(quad%mesh_part==0)then
                associate(colors=>shading(shade_index(quad%face,quad%object)))
                    rgb=colors%rgb(:,quad%vertices)
                    call buffer%shaded_quad(points,rgb,opacity,rows,base=quad%vertices(1), &
                        images=s%document%scene%textures%items,lighting=colors%overlay,workspace=raster_cache,batch=colors%batch)
                end associate
            else if (parts(quad%mesh_part)%field) then
                call draw_field(buffer,parts(quad%mesh_part),points,quad%mesh_cell,rows,quad%vertices)
            else
                picked=cell_selected(selection,quad%mesh_part,quad%mesh_cell)
                color=mesh_face_color(camera,points,[1,2,3,4],camera%scale,quad%selected,picked,opacity,parts(quad%mesh_part)%source_rgb,s%options)
                rgb(:,1)=real([color%r,color%g,color%b],dp)
                if(shade_mesh.and..not.picked)rgb(:,1)=default_raster%mesh_shadow_color(points,rgb(:,1),mesh_light)
                call buffer%flat_quad(points,rgb(:,1),opacity,rows)
            end if
        end subroutine paint_quad_fill

        subroutine paint_mesh_quad_edges(buffer,quad,rows)
            type(viewport_depth_t),intent(inout) :: buffer
            integer,optional,intent(in) :: rows(2)
            type(screen_quad),intent(in) :: quad
            real(dp) :: points(3,4),line_rgb(3),thickness,offset
            integer :: step,next,alpha
            logical :: picked,hovered

            associate(piece=>parts(quad%mesh_part))
                picked=cell_selected(selection,quad%mesh_part,quad%mesh_cell)
                hovered=.not.separate.and.all(s%canvas_gesture%viewport_mesh_hover==[piece%mesh,piece%part,quad%mesh_cell])
                points=piece%points(:,quad%vertices)
            end associate
            call mesh_edge_style(parts(quad%mesh_part),line_rgb,thickness,offset)
            alpha=shared_mesh_opacity(1)
            call highlight_cell(s,picked,hovered,line_rgb,thickness,alpha,245)
            do step=1,4
                next=mod(step,4)+1
                call buffer%line(points(:,step),points(:,next),line_rgb,alpha,thickness,offset,rows)
            end do
        end subroutine paint_mesh_quad_edges

        subroutine draw_sections(edges,buffer,rows)
            integer,optional,intent(in) :: rows(2)
            type(viewport_depth_t),optional,intent(inout) :: buffer
            logical,intent(in) :: edges
            real(dp) :: rgb(3),line_rgb(3),thickness
            type(QColor) :: color
            integer :: part,face,vertex,next,alpha
            logical :: selected,picked,cell_hovered

            do part=1,size(parts)
                if(.not.allocated(parts(part)%section_faces))cycle
                associate(piece=>parts(part))
                    selected=.not.separate.and.piece%mesh==s%selected_mesh
                    do face=1,size(piece%section_faces)
                        associate(poly=>piece%section_faces(face))
                            if(.not.poly%front.and..not.wireframe)cycle
                            if(present(rows).and.camera%is_visible(maxval(poly%points(3,:poly%count))))then
                                if(maxval(poly%points(2,:poly%count))<lower(2)+(rows(1)-1)*real(pixel_step,dp)-max(mesh_margin,2.0_dp*pixel_step))cycle
                                if(minval(poly%points(2,:poly%count))>lower(2)+rows(2)*real(pixel_step,dp)+max(mesh_margin,2.0_dp*pixel_step))cycle
                            end if
                            picked=cell_selected(selection,part,poly%cell)
                            cell_hovered=.not.separate.and.all(s%canvas_gesture%viewport_mesh_hover==[piece%mesh,piece%part,poly%cell])
                            if(edges)then
                                line_rgb=mesh_ink_rgb(s%options,[208,161,100])
                                thickness=0.85_dp*s%options%value(opt_mesh_width)
                                alpha=mesh_alpha(s%options,230)
                                if(piece%source_rgb(1)>=0)call mesh_edge_style(piece,line_rgb,thickness)
                                if(poly%side==0)line_rgb=mesh_ink_rgb(s%options,[103,210,205])
                                call highlight_cell(s,picked,cell_hovered,line_rgb,thickness,alpha,230)
                                if(wireframe)call painter%setPen(QPen(QColor(nint(line_rgb(1)),nint(line_rgb(2)), &
                                    nint(line_rgb(3)),alpha),thickness))
                                do vertex=1,poly%count
                                    next=mod(vertex,poly%count)+1
                                    if(wireframe)then
                                        call draw_projected_path(painter,camera,poly%points(:,[vertex,next]))
                                    else
                                        call buffer%line(poly%points(:,vertex),poly%points(:,next),line_rgb,alpha,thickness,bias,rows)
                                    end if
                                end do
                            else if (piece%field) then
                                call draw_field(buffer,piece,poly%points(:,:poly%count),poly%cell,rows,section=face)
                            else
                                color=mesh_section_color(camera,poly,camera%scale,selected,picked,255,piece%source_rgb,s%options)
                                rgb=real([color%r,color%g,color%b],dp)
                                if(shade_mesh.and..not.picked)rgb=default_raster%mesh_shadow_color(poly%points(:,:poly%count),rgb,mesh_light)
                                call buffer%section_polygon(poly%points(:,:poly%count),rgb)
                            end if
                        end associate
                    end do
                end associate
            end do
        end subroutine draw_sections

    end subroutine paint_viewport_geometry

    subroutine highlight_cell(s,picked,hovered,ink,thickness,alpha,selected_alpha)
        type(studio_t),intent(in) :: s
        logical,intent(in) :: picked,hovered
        real(dp),intent(inout) :: ink(3),thickness
        integer,intent(inout) :: alpha
        integer,intent(in) :: selected_alpha

        if(picked.and.s%options%value(opt_select_alpha)>0)then
            ink=mesh_selection_rgb(s%options,[252,211,255])
            thickness=1.85_dp*s%options%value(opt_select_width)
            alpha=s%options%alpha(opt_select_alpha,selected_alpha)
        else if(hovered)then
            ink=hover_ink
            thickness=1.5_dp
        end if
    end subroutine

    logical function cell_selected(selection,part,cell) result(selected)
        type(mesh_cell_selection),intent(in) :: selection(:)
        integer,intent(in) :: part,cell

        selected=.false.
        if(.not.allocated(selection(part)%selected))return
        if(cell<1.or.cell>size(selection(part)%selected))return
        selected=selection(part)%selected(cell)
    end function cell_selected

    subroutine index_mesh_cell_selection(s,parts,selection)
        type(studio_t),intent(in) :: s
        type(projected_mesh_part),intent(in) :: parts(:)
        type(mesh_cell_selection),intent(inout) :: selection(:)
        integer,allocatable :: mesh_ranges(:,:)
        integer :: i,mesh

        if(size(parts)==0)return
        allocate(mesh_ranges(2,maxval(parts%mesh)),source=0)
        do i=1,size(parts)
            mesh=parts(i)%mesh
            if(mesh_ranges(1,mesh)==0)mesh_ranges(1,mesh)=i
            mesh_ranges(2,mesh)=i
        end do
        if(s%selection%is_set())then
            do i=1,s%selection%count()
                associate(target=>s%selection%at(i))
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

    integer function mesh_capacity(s,piece) result(capacity)
        type(studio_t),intent(in) :: s
        type(projected_mesh_part),intent(in) :: piece
        integer :: n(3)

        capacity=0
        if(allocated(piece%section_faces))return
        n=piece%upper-piece%lower
        select case(s%document%meshes(piece%mesh)%kind)
        case(2)
            capacity=n(1)*n(2)
        case(3)
            capacity=2*(n(1)*n(2)+(n(1)+n(2))*n(3))
        case default
            return
        end select
    end function

    integer function face_material(s,patch,face) result(id)
        type(studio_t),intent(in) :: s
        type(projected_patch),intent(in) :: patch
        integer,intent(in) :: face

        id=0
        if(.not.s%display%render.or.patch%diagnostic.or..not.allocated(s%document%scene%library%items))return
        id=effective_material_id(s%document%scene,patch%kind,patch%variant,face)
    end function face_material

    logical function maps_opacity(s,id)
        type(studio_t),intent(in) :: s
        integer,intent(in) :: id

        maps_opacity=.false.
        if(id>0)maps_opacity=s%document%scene%library%items(id)%detail%channel(3)>0
    end function maps_opacity

    subroutine paint_highlights(painter,s,camera,objects,parts,coverage,canvas)
        !! This pass never requests lighting, shadow rays, textures or a new scene index.
        type(QPainter),intent(inout) :: painter
        type(studio_t),intent(in) :: s
        type(camera_t),intent(in) :: camera
        type(projected_patch),intent(in) :: objects(:)
        type(projected_mesh_part),intent(in) :: parts(:)
        logical,intent(in) :: coverage(:,:)
        integer,intent(in) :: canvas(2)
        type(screen_bounds),allocatable :: boxes(:,:),meshes(:)
        type(projected_patch),allocatable :: opaque(:)
        type(projected_mesh_part),allocatable :: occluders(:)
        type(mesh_cell_selection),allocatable :: selection(:)
        type(viewport_depth_t) :: tile
        real(dp),allocatable :: ranges(:,:)
        real(dp) :: bias,clip(4)
        integer :: lo(2),hi(2),first,height,samples,rows,i
        logical :: retained

        if(size(objects)+size(parts)==0)return
        allocate(boxes(6,size(objects)),meshes(size(parts)),ranges(2,size(objects)))
        call viewport_geometry_bounds(camera,objects,parts,canvas,lo,hi,ranges,boxes,meshes, &
            1+max(4.0_dp,4*s%options%value(opt_select_width)))
        if(any(lo>=hi))return
        samples=viewport_sample_count(s)
        bias=0.85_dp/camera%scale
        allocate(selection(size(parts)))
        if(s%mesh_shaded)call index_mesh_cell_selection(s,parts,selection)
        retained=allocated(s%display_cache%visible%depth)
        if(retained)retained=size(s%display_cache%visible%depth,1)==samples
        if(.not.retained)then
            ! Trace can start without a raster frame. Reconstruct only intersecting
            ! opaque coverage, using the same display grids and native mesh cells.
            clip=real([lo,hi],dp)
            call project_scene(s,camera,opaque,clip=clip,display=.true.,highlights=.false.,covered=coverage,indexed=.true.)
            call project_visible_meshes(s,camera,.false.,occluders,clip=clip,display=.true.)
        end if
        ! Bound temporary sample storage even for large selections at 64x AA.
        rows=max(1,2097152/samples/(hi(1)-lo(1)))
        do first=lo(2),hi(2)-1,rows
            height=min(rows,hi(2)-first)
            call tile%initialize(hi(1)-lo(1),height,lo(1),first,sample_count=samples,camera=camera)
            if(.not.tile%is_ready())return
            if(retained)then
                call tile%restore_depth(s%display_cache%visible%depth,s%display_cache%visible%origin)
            else
                do i=1,size(opaque)
                    call faces(opaque(i),.true.)
                end do
                if(s%mesh_shaded)call mesh_faces(occluders,.true.)
                call tile%clear_ink()
            end if
            do i=1,size(objects)
                if(ranges(2,i)<first-8.or.ranges(1,i)>first+height+8)cycle
                if(objects(i)%variant<1)cycle
                if(coverage(objects(i)%variant,objects(i)%kind))cycle
                call faces(objects(i),.false.)
                call draw_patch_lines(s,objects(i),bias,camera,0,tile,overlay=.true.)
            end do
            if(s%mesh_shaded)call mesh_faces(parts,.false.)
            call tile%paint(painter)
        end do
    contains
        subroutine faces(patch,depth_only)
            type(projected_patch),intent(in) :: patch
            logical,intent(in) :: depth_only
            integer :: side,axes(2),shape(2),alpha
            real(dp) :: tint(3),amount

            if(patch%kind<2)return
            do side=1,merge(6,1,patch%kind==3)
                alpha=face_opacity(patch,side)
                if(depth_only)then
                    if(alpha/=255.or.maps_opacity(s,face_material(s,patch,side)))cycle
                    tint=0
                else
                    call face_ink(s,patch,side,tint,amount)
                    alpha=nint(alpha*amount)
                    if(alpha==0)cycle
                end if
                call projected_face_axes(patch,side,axes,shape)
                if(patch%kind==2)then
                    call tile%flat_grid(patch%points,shape,tint,alpha)
                else
                    call tile%flat_grid(patch%boundary(:,patch%offset(side-1)+1:patch%offset(side)),shape,tint,alpha)
                end if
            end do
        end subroutine

        subroutine mesh_faces(pieces,depth_only)
            type(projected_mesh_part),intent(in) :: pieces(:)
            logical,intent(in) :: depth_only
            type(screen_quad),allocatable :: quads(:)
            integer :: part,face,n,capacity
            logical :: whole

            do part=1,size(pieces)
                associate(piece=>pieces(part))
                    whole=.false.
                    if(depth_only)then
                        if(piece%overlay)cycle
                        if(.not.piece%field.and.s%mesh_view==mesh_lattice.and..not.allocated(piece%section_faces))then
                            if(s%document%meshes(piece%mesh)%kind==3)cycle
                        end if
                    else
                        whole=mesh_in_selection(s,piece%mesh,whole_only=.true.)
                        if(.not.(whole.or.allocated(selection(part)%selected).or. &
                            all(s%canvas_gesture%viewport_mesh_hover(:2)==[piece%mesh,piece%part])))cycle
                    end if
                    if(allocated(piece%section_faces))then
                        do face=1,size(piece%section_faces)
                            associate(poly=>piece%section_faces(face))
                                if(poly%front)call polygon(piece,part,poly%cell,poly%points(:,:poly%count),depth_only,whole)
                            end associate
                        end do
                    else
                        capacity=mesh_capacity(s,piece)
                        if(capacity==0)cycle
                        allocate(quads(capacity))
                        n=0
                        call add_mesh_faces(camera,quads,n,s,piece,part,whole,canvas)
                        do face=1,n
                            call polygon(piece,part,quads(face)%mesh_cell,piece%points(:,quads(face)%vertices),depth_only,whole)
                        end do
                        deallocate(quads)
                    end if
                end associate
            end do
        end subroutine

        subroutine polygon(piece,part,id,points,depth_only,whole)
            type(projected_mesh_part),intent(in) :: piece
            integer,intent(in) :: part,id
            real(dp),intent(in) :: points(:,:)
            logical,intent(in) :: depth_only,whole
            integer :: vertex,alpha
            real(dp) :: ink(3),width
            logical :: picked,hovered

            if(depth_only)then
                if(allocated(piece%section_faces))then
                    call tile%section_polygon(points,[0.0_dp,0.0_dp,0.0_dp])
                else
                    call tile%flat_quad(points,[0.0_dp,0.0_dp,0.0_dp],255)
                end if
                return
            end if
            picked=whole.or.cell_selected(selection,part,id)
            hovered=all(s%canvas_gesture%viewport_mesh_hover==[piece%mesh,piece%part,id])
            if(.not.(picked.or.hovered))return
            if(.not.hovered.and.s%options%value(opt_select_alpha)<=0)return
            alpha=235
            ink=hover_ink
            width=1.5_dp
            call highlight_cell(s,picked,hovered,ink,width,alpha,245)
            if(.not.piece%field.and.size(points,2)==4)call tile%flat_quad(points,ink,alpha/4)
            do vertex=1,size(points,2)
                call tile%line(points(:,vertex),points(:,mod(vertex,size(points,2))+1),ink,alpha,width,bias)
            end do
        end subroutine
    end subroutine paint_highlights

    subroutine viewport_geometry_bounds(camera,objects,parts,canvas,lower,upper,patch_y,patch_bounds,mesh_bounds,margin)
        real(dp),intent(in) :: margin
        type(camera_t),intent(in) :: camera
        type(projected_patch),intent(in) :: objects(:)
        type(projected_mesh_part),intent(in) :: parts(:)
        integer,intent(in) :: canvas(2)
        integer,intent(out) :: lower(2),upper(2)
        real(dp),intent(out) :: patch_y(2,size(objects))
        type(screen_bounds),intent(out) :: patch_bounds(:,:),mesh_bounds(:)
        real(dp) :: lo(2),hi(2),patch_lo(2),patch_hi(2)
        integer :: i,side,threads

        lo=real(canvas,dp)
        hi=0.0_dp
        threads=viewport_thread_count(size(objects),128)
        !$omp parallel do if(size(objects)>=128.and.threads>1) num_threads(threads) schedule(static) default(none) &
        !$omp shared(objects,patch_bounds,patch_y,camera) private(patch_lo,patch_hi,side) reduction(min:lo) reduction(max:hi)
        do i=1,size(objects)
            associate(patch=>objects(i))
                if(patch%kind==3)then
                    patch_lo=huge(1.0_dp)
                    patch_hi=-huge(1.0_dp)
                    do side=1,6
                        patch_bounds(side,i)=projected_bounds(patch%boundary(:,patch%offset(side-1)+1:patch%offset(side)),camera)
                        patch_lo=min(patch_lo,patch_bounds(side,i)%lower)
                        patch_hi=max(patch_hi,patch_bounds(side,i)%upper)
                    end do
                else
                    patch_bounds(1,i)=projected_bounds(patch%points,camera)
                    patch_lo=patch_bounds(1,i)%lower
                    patch_hi=patch_bounds(1,i)%upper
                end if
                lo=min(lo,patch_lo)
                hi=max(hi,patch_hi)
                patch_y(:,i)=[patch_lo(2),patch_hi(2)]
            end associate
        end do
        !$omp end parallel do
        do i=1,size(parts)
            mesh_bounds(i)=projected_bounds(parts(i)%points,camera)
            lo=min(lo,mesh_bounds(i)%lower)
            hi=max(hi,mesh_bounds(i)%upper)
        end do
        lower=floor(min(real(canvas,dp),max(0.0_dp,lo-margin)))
        upper=ceiling(min(real(canvas,dp),max(0.0_dp,hi+margin)))
    end subroutine viewport_geometry_bounds

    pure function projected_bounds(points,camera) result(bounds)
        type(camera_t),intent(in) :: camera
        real(dp) :: extent(4)
        real(dp),intent(in) :: points(:,:)
        type(screen_bounds) :: bounds
        integer :: i

        bounds%far=huge(1.0_dp)
        bounds%near=-huge(1.0_dp)
        bounds%lower=huge(1.0_dp)
        bounds%upper=-huge(1.0_dp)
        do i=1,size(points,2)
            bounds%far=min(bounds%far,points(3,i))
            bounds%near=max(bounds%near,points(3,i))
            bounds%lower=min(bounds%lower,points(:2,i))
            bounds%upper=max(bounds%upper,points(:2,i))
        end do
        if(camera%distance>0.and..not.camera%is_visible(bounds%near))then
            extent=camera%projected_bounds(points)
            bounds%lower=extent(:2)
            bounds%upper=extent(3:)
        end if
    end function projected_bounds

    subroutine append_face(camera,quads,used,points,counts,canvas,side,object,selected)
        type(camera_t),intent(in) :: camera
        type(screen_quad),intent(inout) :: quads(:)
        integer,intent(inout) :: used
        real(dp),intent(in) :: points(:,:)
        integer,intent(in) :: counts(2),canvas(2),side,object
        logical,intent(in) :: selected
        integer :: offsets(4),i,j,base,vertices(4),width
        real(dp) :: clip(4)

        width=counts(1)
        offsets=cad_grid%quad_offsets(width)
        clip=[0.0_dp,0.0_dp,real(canvas,dp)]
        do j=1,counts(2)-1
            do i=1,width-1
                base=i+(j-1)*width
                vertices=base+offsets
                if(.not.viewport_quad_intersects(camera,points,vertices,clip))cycle
                used=used+1
                quads(used)=screen_quad(vertices,side,object,0.25_dp*sum(points(3,vertices)),selected,0,0)
            end do
        end do
    end subroutine append_face

    subroutine face_ink(s,patch,side,tint,amount)
        type(studio_t),intent(in) :: s
        type(projected_patch),intent(in) :: patch
        integer,intent(in) :: side
        real(dp),intent(out) :: tint(3),amount

        tint=0
        amount=0
        if(feature_selected(patch,pick_face,side))then
            tint=s%options%rgb(opt_select_color)
            amount=0.30_dp*(s%options%value(opt_select_alpha)/100)
        else if(all(s%canvas_gesture%viewport_hover==[patch%kind,patch%variant,pick_face,side]))then
            tint=hover_ink
            amount=0.12_dp
        end if
    end subroutine

    function face_lighting(s,patch,side,camera,key,rig,visibility,textured,plain) result(lighting)
        type(render_context),intent(in) :: rig
        type(scene_t),pointer,intent(in) :: visibility
        type(camera_t),intent(in) :: camera
        type(render_settings),intent(in) :: key
        logical,intent(in) :: textured,plain
        type(studio_t),intent(in) :: s
        type(projected_patch),intent(in) :: patch
        integer,intent(in) :: side
        type(render_context) :: lighting
        type(studio_material) :: finish
        real(dp) :: base(3),tint(3),amount

        finish=patch%material
        if(allocated(patch%faces))finish=patch%faces(side)
        if(.not.s%display%render)then
            finish%metallic=-1
            finish%roughness=-1
        end if
        base=real(default_material_rgb(:,patch%kind),dp)
        if(textured)base=255
        if(all(finish%rgb>=0))base=real(finish%rgb,dp)
        tint=0
        amount=0
        if(.not.plain)call face_ink(s,patch,side,tint,amount)
        lighting%render_settings=key
        lighting%pixels_per_unit=camera%scale
        lighting%base=base
        lighting%tint=tint
        lighting%amount=amount
        lighting%metallic=0.01_dp*finish%metallic
        lighting%roughness=0.01_dp*finish%roughness
        lighting%camera=camera
        lighting%sources=>rig%sources
        lighting%visibility=>visibility
        lighting%receiver=patch%kind
        lighting%environment=>rig%environment
    end function face_lighting

    subroutine draw_patch_lines(s,patch,bias,camera,suppressed_edges,buffer,rows,painter,bounds,plain,overlay)
        logical,optional,intent(in) :: plain,overlay
        type(camera_t),intent(in) :: camera
        type(QPainter),optional,intent(inout) :: painter
        type(screen_bounds),optional,intent(in) :: bounds
        integer,optional,intent(in) :: rows(2)
        type(studio_t),intent(in) :: s
        type(projected_patch),intent(in) :: patch
        real(dp),intent(in) :: bias
        integer,intent(in) :: suppressed_edges
        type(viewport_depth_t),intent(inout),optional :: buffer
        real(dp) :: ink(3),width,pen_ink(3),pen_width,span(3),tolerance,edge_rgb(3)
        integer :: stride
        integer(int64) :: first,last
        type(screen_bounds) :: grid
        integer :: edge,step,sides(2),vertex,alpha,hover(2),pen_alpha,edge_alpha
        logical :: selected,emphasized,prehighlight,edges,wireframe,closed(3),highlight,features

        hover=0
        pen_ink=0.0_dp; pen_width=0.0_dp; pen_alpha=-1
        if(all(s%canvas_gesture%viewport_hover(:2)==[patch%kind,patch%variant]))hover=s%canvas_gesture%viewport_hover(3:)
        highlight=s%options%value(opt_select_alpha)>0
        if(present(plain))then
            if(plain)then
                hover=0
                highlight=.false.
            end if
        end if
        selected=highlight.and.((patch%selection_marked.and.patch%feature==0).or.patch%group_member)
        if(patch%group_member.and.s%join_view%group>0.and.s%join_view%group==s%selected_multipatch)selected=.false.
        wireframe=s%viewport_style==viewport_wireframe.or.(highlight.and.patch%selected.and..not.s%layers(1))
        edges=s%geometry_edges.or.wireframe
        if(present(overlay))then
            if(overlay)then
                edges=.false.
                if(patch%kind==1.and..not.selected.and.hover(1)==0)return
            end if
        end if
        if(patch%kind==1)then
            ink=real(default_material_rgb(:,1),dp)
            if(all(patch%material%rgb>=0))ink=real(patch%material%rgb,dp)
            if(hover(1)>0)ink=hover_ink
            alpha=patch%material%opacity
            width=merge(5.0_dp,2.1_dp,patch%is_point)
            if(selected)then
                ink=s%options%rgb(opt_select_color)
                alpha=s%options%alpha(opt_select_alpha,alpha)
                width=merge(8.0_dp,3.0_dp,patch%is_point)*s%options%value(opt_select_width)
            end if
            if(patch%is_point)then
                call draw_path(patch%points(:,:1),ink,alpha,width)
            else
                call draw_path(patch%points,ink,alpha,width)
            end if
            return
        end if
        features=highlight.and.(patch%feature/=0.or.any(patch%selected_features/=0))
        if(.not.(edges.or.selected.or.any(hover/=0).or.features))return
        if(.not.(wireframe.or.selected.or.features.or.any(hover/=0)))then
            if(patch%kind==2.and.iand(suppressed_edges,15)==15)return
            if(s%options%value(opt_edge_alpha)==0)return
        end if
        closed=.false.
        if(edges.and..not.wireframe.and.any(patch%counts(:patch%kind)>=4))then
            ! Surface bounds already cover this grid. Volumes have separate face grids.
            if(patch%kind==2.and.present(bounds))then
                grid=bounds
            else
                grid=projected_bounds(patch%points,camera)
            end if
            if(any(grid%upper<grid%lower))return
            span=[grid%upper-grid%lower,grid%near-grid%far]
            span(:2)=span(:2)/camera%scale
            if(camera%distance>0)span(:2)=span(:2)*max(camera%near,camera%distance-grid%near)/camera%distance
            tolerance=1.0e-7_dp*maxval(span)
            closed(:patch%kind)=[(smooth_closed_axis(patch,step,camera,tolerance),step=1,patch%kind)]
        end if
        edge_rgb=s%options%rgb(opt_edge_color)
        edge_alpha=s%options%alpha(opt_edge_alpha)
        if(wireframe)then
            if(s%options%value(opt_edge_color)==view_fields(opt_edge_color)%initial)edge_rgb=[165.0_dp,203.0_dp,222.0_dp]
            if(patch%group_member.and.s%join_view%colors.and.s%join_view%group>0)edge_rgb=real(patch%material%rgb,dp)
        end if
        do edge=1,edge_total(patch%kind)
            call projected_edge_range(patch,edge,sides,first,last,stride)
            emphasized=.false.
            if(features)then
                emphasized=feature_selected(patch,pick_edge,edge)
                if(sides(1)>0)emphasized=emphasized.or.feature_selected(patch,pick_face,sides(1))
                if(sides(2)>0)emphasized=emphasized.or.feature_selected(patch,pick_face,sides(2))
                if(patch%kind==2)emphasized=emphasized.or.feature_selected(patch,pick_face,1)
            end if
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
            ink=edge_rgb
            alpha=edge_alpha
            width=s%options%value(opt_edge_width)
            if(prehighlight)then
                ink=hover_ink; alpha=235; width=1.55_dp
            end if
            if(selected.or.emphasized)then
                ink=s%options%rgb(opt_select_color)
                alpha=s%options%alpha(opt_select_alpha,merge(255,215,emphasized))
                width=merge(2.5_dp,1.45_dp,emphasized)*s%options%value(opt_select_width)
            end if
            if(patch%kind==3)then
                call draw_path(patch%boundary(:,first:last:stride),ink,alpha,width)
            else
                call draw_path(patch%points(:,first:last:stride),ink,alpha,width)
            end if
        end do
        if(.not.features.and.hover(1)/=pick_vertex)return
        do vertex=1,2**patch%kind
            emphasized=highlight.and.feature_selected(patch,pick_vertex,vertex)
            if(.not.emphasized.and..not.all(hover==[pick_vertex,vertex]))cycle
            step=corner_sample(patch%counts,patch%kind,vertex)
            ink=hover_ink
            alpha=255
            width=6.0_dp
            if(emphasized)then
                ink=s%options%rgb(opt_select_color)
                alpha=s%options%alpha(opt_select_alpha)
                width=8.0_dp*s%options%value(opt_select_width)
            end if
            call draw_path(patch%points(:,step:step),ink,alpha,width)
        end do
    contains
        subroutine draw_path(points,rgb,opacity,thickness)
            real(dp),intent(in) :: points(:,:),rgb(3),thickness
            integer,intent(in) :: opacity
            type(QColor) :: color
            integer :: n

            n=size(points,2)
            if(n==0.or.opacity==0)return
            if(present(buffer))then
                call buffer%polyline(points,rgb,opacity,thickness,bias,rows)
            else
                color=QColor(nint(rgb(1)),nint(rgb(2)),nint(rgb(3)),opacity)
                if(n==1)then
                    if(.not.camera%is_visible(points(3,1)))return
                    call painter%setPen(QPen(style=Qt_NoPen))
                    call painter%setBrush(color)
                    call draw_dot(painter,points(:2,1),0.5_dp*thickness)
                else
                    if(opacity/=pen_alpha.or.thickness/=pen_width.or.any(rgb/=pen_ink))then
                        call painter%setPen(QPen(color,thickness))
                        pen_ink=rgb; pen_width=thickness; pen_alpha=opacity
                    end if
                    call draw_projected_path(painter,camera,points)
                end if
            end if
        end subroutine draw_path
    end subroutine draw_patch_lines

    pure logical function feature_selected(patch,feature,item) result(selected)
        type(projected_patch),intent(in) :: patch
        integer,intent(in) :: feature,item

        selected=(patch%feature==feature.and.patch%feature_number==item).or.btest(patch%selected_features(feature),item-1)
    end function feature_selected

    logical function smooth_closed_axis(patch,axis,camera,tolerance) result(closed)
        type(camera_t),intent(in) :: camera
        type(projected_patch),intent(in) :: patch
        integer,intent(in) :: axis
        real(dp),intent(in) :: tolerance
        integer :: first,second,i,j,start,finish,stride(3)
        real(dp) :: a(3),b(3),separation(3),length

        closed=.false.
        if(patch%counts(axis)<4)return
        first=mod(axis,3)+1
        second=mod(axis+1,3)+1
        stride=[1,patch%counts(1),product(patch%counts(:2))]
        do j=0,patch%counts(second)-1
            do i=0,patch%counts(first)-1
                start=1+i*stride(first)+j*stride(second)
                finish=start+(patch%counts(axis)-1)*stride(axis)
                if(camera%distance>0)then
                    separation=camera%view_position(patch%points(:,start))-camera%view_position(patch%points(:,finish))
                else
                    separation=patch%points(:,start)-patch%points(:,finish)
                    separation(:2)=separation(:2)/camera%scale
                end if
                if(norm2(separation)>tolerance)then
                    closed=.false.
                    return
                end if
                if(camera%distance>0)then
                    a=camera%view_position(patch%points(:,start+stride(axis)))-camera%view_position(patch%points(:,start))
                    b=camera%view_position(patch%points(:,finish))-camera%view_position(patch%points(:,finish-stride(axis)))
                else
                    a=patch%points(:,start+stride(axis))-patch%points(:,start)
                    b=patch%points(:,finish)-patch%points(:,finish-stride(axis))
                    a(:2)=a(:2)/camera%scale
                    b(:2)=b(:2)/camera%scale
                end if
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

    subroutine sort_face_indices(depths,indices,threads)
        real(dp),intent(in) :: depths(:)
        integer,intent(inout) :: indices(:)
        integer,intent(in) :: threads

        !$omp parallel if(size(indices)>=65536.and.threads>1) num_threads(threads) default(none) shared(depths,indices)
        !$omp single
        call sort_depth_indices(depths,indices,1,size(indices))
        !$omp end single
        !$omp end parallel
    end subroutine sort_face_indices

    recursive subroutine sort_depth_indices(depths,indices,first,last)
        real(dp),intent(in) :: depths(:)
        integer,intent(inout) :: indices(:)
        integer,intent(in) :: first,last
        real(dp) :: pivot
        integer :: i,j,swapped

        if(first>=last)return
        pivot=depths(indices(first+(last-first)/2))
        i=first; j=last
        do
            do while(depths(indices(i))<pivot); i=i+1; end do
            do while(depths(indices(j))>pivot); j=j-1; end do
            if(i>j)exit
            swapped=indices(i); indices(i)=indices(j); indices(j)=swapped
            i=i+1; j=j-1
            if(i>j)exit
        end do
        ! Partition exactly as in the serial pass, including equal-depth faces.
        ! Only independent subranges of large draws run concurrently.
        if(last-first>=32768)then
            !$omp task default(none) shared(depths,indices) firstprivate(first,j)
            call sort_depth_indices(depths,indices,first,j)
            !$omp end task
            call sort_depth_indices(depths,indices,i,last)
            !$omp taskwait
            return
        end if
        if(first<j)call sort_depth_indices(depths,indices,first,j)
        if(i<last)call sort_depth_indices(depths,indices,i,last)
    end subroutine sort_depth_indices

end module forcad_studio_viewport_geometry
