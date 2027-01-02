! World geometry for ray queries. Never use projected or camera-culled objects here.
module forcad_studio_visibility
    use, intrinsic :: iso_fortran_env, only: int64
    use forcad_core, only: topology, frame_t => frame, quad_perimeter
    use forcad_render, only: render_quad_t => render_quad, empty_scene
    use forcad_studio_system_memory, only: operation_memory_budget,memory_limit_message
    use forcad_studio_display_cache, only: viewport_shadow_cache,visibility_sources,shadow_patch
    use forcad_studio_state, only: studio_t, dp, scene_patch_drawn, mesh_layer
    use forcad_studio_scene, only: effective_material
    use forcad_studio_materials, only: studio_material
    use forcad_studio_refinement, only: display_grid_current
    use forcad_studio_edit_history, only: document_undo_stamp
    use forcad_studio_knot_interaction, only: knot_edit_in_progress
    use forcad_studio_patch_groups, only: multipatch_contains,count_multipatches
    use forcad_studio_viewport_transform, only: transform_drag_matches
    use forcad_studio_viewport_shapes, only: preview_transform
    use forcad_studio_viewport_camera, only: active_field_mesh,mesh_drawable,mesh_volume_limits,viewport_thread_count
    use forcad_studio_viewport_mesh, only: mesh_covered_patches,mesh_section_position,mesh_world_points,mesh_overlays_patch,mesh_hidden_sides
    use forcad_studio_mesh_section, only: mesh_section_face,build_mesh_section,mesh_boundary_cells,mesh_hex_faces

    implicit none(type,external)
    private
    public :: prepare_visibility

    ! Keep short builds synchronous to avoid a second frame on small models.
    integer,parameter :: background_faces=250000

    type :: mesh_block
        integer :: id=0,part,lower(3),upper(3),hidden_sides=0
        logical :: moving,deformed=.false.
        type(mesh_section_face),allocatable :: faces(:)
    end type

contains

    subroutine prepare_visibility(s,cache,ok,warning,max_bytes,background)
        type(studio_t),intent(in) :: s
        type(viewport_shadow_cache),intent(inout) :: cache
        logical,intent(out) :: ok
        character(:),allocatable,optional,intent(out) :: warning
        integer(int64),optional,intent(in) :: max_bytes
        logical,optional,intent(in) :: background
        type(visibility_sources) :: sources
        type(render_quad_t),allocatable :: quads(:)
        type(mesh_block),allocatable :: blocks(:)
        integer(int64) :: total,needed,budget,snapshot_bytes
        integer,allocatable :: offset(:)
        integer :: i,used,status,threads,written,first,last,base,count
        logical :: moving,recycle,defer,refit

        ok=.false.
        defer=.false.
        if(present(background))defer=background
        if(defer.and.associated(s%display_cache%rays))return
        moving=transform_drag_matches(s)
        call visible_sources(s,moving,sources)
        ! Recheck the source key even after a worker completion. A project
        ! change or geometry edit may have overtaken the detached build.
        if(unchanged(cache%sources,sources,first,last))then
            cache%sources%stamp=sources%stamp
            if(allocated(cache%pending))then
                if(defer)return
                call cache%resolve()
            end if
            call result()
            return
        end if
        if(allocated(cache%error))deallocate(cache%error)
        if(allocated(cache%pending))deallocate(cache%pending)
        if(allocated(cache%native))deallocate(cache%native)
        if(sources%direct.and.sources%live)then
            call reject('Finish editing the preview before using direct NURBS rays.')
            return
        end if

        allocate(offset(0:sources%count),stat=status)
        if(status/=0)then
            call reject('Could not allocate ray patch ranges. Free memory or hide objects.')
            return
        end if
        total=0
        offset(0)=0
        do i=1,sources%count
            if(.not.sources%direct)call patch_size(sources%patches(i),total)
            if(total>=huge(0))exit
            offset(i)=int(total)
        end do
        if(total<huge(0))call visible_blocks(s,sources,moving,blocks,total)
        needed=empty_scene%storage(total)
        if(needed==huge(needed))then
            call reject('Too many quads for the ray index. Hide objects or reduce detail.')
            return
        end if

        ! Camera motion reuses the whole index above. With a matching face count
        ! a geometry edit rewrites its native storage without a second face array.
        recycle=.not.sources%direct.and..not.cache%sources%direct.and.total>0.and.cache%index%count()==total
        refit=sources%direct.and.first>0
        if(.not.recycle.and..not.refit)call cache%index%clear()
        snapshot_bytes=0
        if(sources%direct)then
            snapshot_bytes=int(sources%count,int64)*(storage_size(cache%native)/8)+native_bytes(s,sources)
            needed=needed+snapshot_bytes
        end if
        if(present(max_bytes))then
            budget=max_bytes
        else if(recycle.or.(total==0.and..not.sources%direct))then
            budget=needed
        else
            budget=operation_memory_budget()
        end if
        if(needed>budget)then
            call reject(memory_limit_message('Ray index',needed,budget)//' Hide objects or reduce detail.')
            return
        end if
        ! A same-layout edit needs only the changed span. Keep the in-place
        ! full rewrite for large changes, tight budgets and any topology change.
        cache%first_changed=0
        base=0
        if(recycle.and.first>0)then
            count=offset(last)-offset(first-1)
            if(count>0.and.count<=total/2)then
                if(.not.present(max_bytes))budget=needed+min(huge(needed)-needed,operation_memory_budget())
                if(int(count,int64)*(storage_size(render_quad_t())/8)<=budget-needed)then
                    allocate(quads(count),stat=status)
                    if(status==0)then
                        base=offset(first-1)
                        cache%first_changed=base+1
                    end if
                end if
            end if
        end if
        if(cache%first_changed==0)then
            first=1
            last=sources%count
            if(recycle)then
                call cache%index%take_faces(quads,overwrite=.true.)
                status=0
            else
                allocate(quads(total),stat=status)
            end if
            if(status/=0)then
                call reject('Could not allocate ray geometry. Free memory or hide objects.')
                return
            end if
        end if
        ! Fixed slices preserve scene order and keep the full index build
        ! independent of thread scheduling. Live edit data stays on the UI thread.
        if(sources%direct)then
            allocate(cache%native(sources%count),stat=status)
            if(status/=0)then
                call reject('Could not allocate the NURBS snapshot. Free memory or hide objects.')
                return
            end if
            do i=1,sources%count
                associate(p=>sources%patches(i))
                    if(.not.any(p%casts))cycle
                    if(.not.s%document%patches%snapshot(p%kind,p%variant,cache%native(i)))then
                        call reject('Could not read the CAD geometry for direct rendering.')
                        return
                    end if
                end associate
            end do
            cache%budget=budget
            cache%snapshot_bytes=snapshot_bytes
            last=0
        end if
        threads=viewport_thread_count(last-first+1,8)
        used=0
        !$omp parallel do default(none) if(threads>1.and.size(quads)>=background_faces.and..not.sources%live) &
        !$omp num_threads(threads) schedule(static) shared(s,sources,moving,quads,offset,first,last,base) &
        !$omp private(written) reduction(+:used)
        do i=first,last
            written=0
            call add_patch(s,sources%patches(i),moving,quads(offset(i-1)+1-base:offset(i)-base),written)
            used=used+written
        end do
        !$omp end parallel do
        deallocate(offset)
        if(cache%first_changed==0)then
            do i=1,size(blocks)
                if(blocks(i)%id/=0)call add_mesh(s,blocks(i),quads,used)
            end do
        end if
        if(used/=size(quads))then
            call reject('The ray face count does not match the visible geometry.')
            return
        end if
        cache%sources=sources
        call move_alloc(quads,cache%pending)
        ! A live drag has no reusable source key. Deferring it would schedule
        ! another build on every completion, even without mouse input.
        if(defer.and.(sources%direct.or.total>=background_faces).and..not.sources%live)return
        call cache%resolve()
        call result()
    contains
        subroutine result()
            ok=.not.allocated(cache%error)
            if(ok)return
            if(present(warning))call move_alloc(cache%error,warning)
            cache%sources=visibility_sources()
        end subroutine

        subroutine reject(message)
            character(*),intent(in) :: message
            call cache%index%clear()
            if(allocated(cache%native))deallocate(cache%native)
            cache%sources=visibility_sources()
            if(present(warning))warning=message
        end subroutine
    end subroutine

    integer(int64) function native_bytes(s,sources) result(bytes)
        type(studio_t),intent(in) :: s
        type(visibility_sources),intent(in) :: sources
        integer(int64) :: numbers
        integer :: i

        ! Allow XYZ plus an optional weight per control and all source knots.
        numbers=0
        do i=1,sources%count
            associate(p=>sources%patches(i))
                if(.not.any(p%casts))cycle
                associate(g=>s%document%scene%catalog(p%kind)%entries(p%variant)%patch)
                    numbers=numbers+4*product(int(g%control_counts,int64))+ &
                        sum(int(g%control_counts(:p%kind),int64)+g%degree(:p%kind)+1)
                end associate
            end associate
        end do
        bytes=numbers*(storage_size(0.0_dp)/8)
    end function

    logical function unchanged(a,b,first,last) result(same)
        type(visibility_sources),intent(in) :: a,b
        integer,intent(out) :: first,last
        integer :: i,lo,hi

        first=0
        last=0
        lo=0
        hi=0
        same=.false.
        if(.not.allocated(a%meshes).or.a%live.or.b%live.or.(a%direct.neqv.b%direct))return
        if(a%document/=b%document.or.a%mesh_generation/=b%mesh_generation.or.a%count/=b%count)return
        if(a%field_revision/=b%field_revision)return
        if(size(a%meshes)/=size(b%meshes))return
        if(any(a%meshes.neqv.b%meshes).or.any(a%layer/=b%layer).or.a%section/=b%section)return
        if((a%positive.neqv.b%positive).or.(a%exact.neqv.b%exact).or.a%cut/=b%cut.or.any(a%plane/=b%plane))return
        do i=1,a%count
            associate(x=>a%patches(i),y=>b%patches(i))
                if(x%kind/=y%kind.or.x%variant/=y%variant.or.x%member/=y%member)return
                if(x%revision/=y%revision)then
                    if(lo==0)lo=i
                    hi=i
                end if
                if(any(x%casts.neqv.y%casts).or.any(x%counts/=y%counts).or.(x%refined.neqv.y%refined))return
            end associate
        end do
        first=lo
        last=hi
        same=lo==0
    end function

    subroutine visible_sources(s,moving,sources)
        type(studio_t),intent(in) :: s
        logical,intent(in) :: moving
        type(visibility_sources),intent(out) :: sources
        integer :: id,kind,n,side,part,field_id
        integer,allocatable :: edits(:,:)
        logical,allocatable :: covered(:,:)
        type(studio_material) :: material
        type(frame_t) :: frame

        field_id=active_field_mesh(s)
        sources%document=s%document%document_revision
        sources%direct=s%options%nurbs().and.s%display%geometry
        if(sources%direct)sources%stamp=document_undo_stamp(s%document)
        sources%live=moving
        allocate(sources%meshes(s%document%mesh_count()),source=.false.)
        if(s%display%meshes.and.s%mesh_shaded)then
            do id=1,size(sources%meshes)
                associate(mesh=>s%document%meshes(id))
                    if(mesh%kind<2)cycle
                    if(.not.mesh_drawable(s,id))cycle
                    if (id==field_id) then
                        sources%meshes(id)=.true.
                        if (allocated(s%document%field_view%parts(1)%displacement)) then
                            sources%field_revision=s%document%field_view%revision
                        end if
                        cycle
                    end if
                    ! An edge overlay alone must not invalidate the CAD ray index.
                    do part=1,size(mesh%parts)
                        if(mesh_overlays_patch(s,mesh%kind,mesh%parts(part)%variant))cycle
                        sources%meshes(id)=.true.
                        exit
                    end do
                end associate
            end do
        end if
        if(any(sources%meshes))then
            sources%mesh_generation=s%document%mesh_generation
            if(s%mesh_view==mesh_layer)sources%layer=[s%mesh_layer_axis,s%mesh_layer_index]
            if(s%section%mode>0)then
                sources%section=s%section%mode
                sources%exact=s%section%exact
                sources%positive=s%section%positive
                sources%cut=merge(s%section%distance,s%section%fraction,s%section%exact)
                frame=s%section%reference_frame(s%document%frames%current(),s%grid_plane)
                sources%plane(:,1)=frame%origin
                sources%plane(:,2)=frame%axes(:,3)
            end if
        end if

        n=1
        if(s%display%geometry)then
            do kind=2,3
                if(allocated(s%document%scene%catalog(kind)%entries))n=n+size(s%document%scene%catalog(kind)%entries)
            end do
        end if
        allocate(sources%patches(n))
        if(n>1)then
            call mesh_covered_patches(s,covered)
            call edited_grids(s,size(covered,1),edits)
            do kind=2,3
                if(.not.allocated(s%document%scene%catalog(kind)%entries))cycle
                do id=1,size(s%document%scene%catalog(kind)%entries)
                    if(covered(id,kind).or..not.scene_patch_drawn(s,kind,id))cycle
                    if(.not.s%layers(1).and.s%selected_multipatch==0.and.s%live_scene%valid.and. &
                        s%live_scene%dimension==kind.and.s%live_scene%variant==id)cycle
                    associate(p=>sources%patches(sources%count+1),entry=>s%document%scene%catalog(kind)%entries(id))
                        p%kind=kind
                        p%variant=id
                        p%revision=entry%revision
                        p%counts=entry%patch%sample_counts
                        ! Hidden faces are absent. Partial opacity is not physical transmission.
                        material=effective_material(s%document%scene,kind,id)
                        p%casts(:merge(6,1,kind==3))=material%opacity>0
                        if(kind==3)then
                            do side=1,6
                                if(entry%face_ids(side)==0)cycle
                                material=effective_material(s%document%scene,kind,id,side)
                                p%casts(side)=material%opacity>0
                            end do
                        end if
                        if(allocated(edits))p%slot=edits(id,kind)
                        if(p%slot/=0)then
                            sources%live=.true.
                            if(p%slot<0)then
                                p%counts=s%knot_drag_grid%counts
                            else if(allocated(s%deformation%draft))then
                                p%counts=s%deformation%draft%resolution
                            else
                                p%counts=s%control_dependency_source%grids(p%slot)%counts
                            end if
                        else if(sources%direct)then
                            ! The native texture mapping uses original parameters.
                            ! Display refinement must never invalidate a direct scene.
                            p%counts=2
                        else if(display_grid_current(s,kind,id))then
                            p%refined=.true.
                            p%counts=s%display_cache%ranks(kind)%entries(id)%counts
                        end if
                    end associate
                    sources%count=sources%count+1
                end do
            end do
        end if
        if(sources%direct.and.sources%count>0)call assembly_boundaries(s,sources)
        if(s%display%geometry.and.allocated(s%tool%grid%points).and.s%tool%kind>=2)then
            sources%live=.true.
            sources%count=sources%count+1
            associate(p=>sources%patches(sources%count))
                p%kind=s%tool%kind
                p%counts=s%tool%grid%counts
                p%casts(:merge(6,1,p%kind==3))=.true.
            end associate
        end if
    end subroutine

    ! Only a validated join between two displayed members hides a volume
    ! interface. No proximity test is made between independent patches.
    subroutine assembly_boundaries(s,sources)
        type(studio_t),intent(in) :: s
        type(visibility_sources),intent(inout) :: sources
        integer,allocatable :: slots(:,:)
        integer :: group,kind,i,id,a,b

        if(count_multipatches(s%document%multipatches)==0)return
        allocate(slots(maxval(sources%patches(:sources%count)%variant),2:3),source=0)
        do i=1,sources%count
            associate(p=>sources%patches(i))
                if(any(p%casts))slots(p%variant,p%kind)=i
            end associate
        end do
        do group=1,count_multipatches(s%document%multipatches)
            associate(entry=>s%document%multipatches%groups(group))
                kind=entry%definition%kind
                if(kind<2.or..not.entry%validation%valid.or..not.allocated(entry%revisions))cycle
                do i=1,size(entry%definition%members)
                    id=entry%definition%members(i)
                    if(s%document%patches%patch_revision(kind,id)/=entry%revisions(i))exit
                end do
                if(i<=size(entry%definition%members))cycle
                do i=1,size(entry%definition%members)
                    id=entry%definition%members(i)
                    if(id>size(slots,1))cycle
                    a=slots(id,kind)
                    if(a==0)cycle
                    if(sources%patches(a)%member==0)sources%patches(a)%member=i
                end do
                if(kind/=3.or..not.allocated(entry%definition%joins))cycle
                do i=1,size(entry%definition%joins)
                    associate(join=>entry%definition%joins(i))
                        if(max(join%patch_a,join%patch_b)>size(slots,1))cycle
                        a=slots(join%patch_a,3)
                        b=slots(join%patch_b,3)
                        if(a==0.or.b==0)cycle
                        if(a==b)then
                            call topology%exclude_interface(sources%patches(a)%casts,join%side_a,join%side_b,join%continuity)
                        else
                            call topology%exclude_interface(sources%patches(a)%casts,join%side_a,join%side_b,join%continuity, &
                                sources%patches(b)%casts)
                        end if
                    end associate
                end do
            end associate
        end do
    end subroutine

    subroutine edited_grids(s,n,edits)
        type(studio_t),intent(in) :: s
        integer,intent(in) :: n
        integer,allocatable,intent(out) :: edits(:,:)
        integer :: i

        if(allocated(s%deformation%draft))then
            associate(d=>s%deformation%draft)
                if(.not.d%samples_current)return
                allocate(edits(n,3),source=0)
                do i=1,size(d%ids)
                    edits(d%ids(i),d%kind)=i
                end do
            end associate
        else if((s%control_dragging.or.s%control_fields%editing).and.allocated(s%control_dependency_source%grids))then
            allocate(edits(n,3),source=0)
            do i=1,size(s%control_dependency_source%grids)
                edits(s%control_dependency_source%grids(i)%id,s%control_drag%kind)=i
            end do
        else if(allocated(s%knot_drag_grid%points))then
            if(.not.knot_edit_in_progress(s))return
            allocate(edits(n,3),source=0)
            edits(s%knot_drag_grid%id,s%entity_kind)=-1
        end if
    end subroutine

    logical function transformed(s,kind,id) result(moves)
        type(studio_t),intent(in) :: s
        integer,intent(in) :: kind,id
        if(s%selected_multipatch>0)then
            moves=multipatch_contains(s%document%multipatches,s%selected_multipatch,kind,id)
        else
            moves=s%live_scene%dimension==kind.and.s%live_scene%variant==id
        end if
    end function

    subroutine patch_layout(p,side,extent,base,step)
        type(shadow_patch),intent(in) :: p
        integer,intent(in) :: side
        integer,intent(out) :: extent(2),base,step(2)
        integer :: axis,axes(2),stride(3)

        axis=merge((side+1)/2,3,p%kind==3)
        axes=[mod(axis,3)+1,mod(axis+1,3)+1]
        extent=p%counts(axes)-1
        base=1
        step=[1,extent(1)+1]
        if(p%kind/=3.or.p%refined)return
        ! Unrefined volumes store all layers. Refined volumes already store six face grids.
        stride=[1,p%counts(1),product(p%counts(:2))]
        if(mod(side,2)==0)base=base+(p%counts(axis)-1)*stride(axis)
        step=stride(axes)
    end subroutine

    subroutine patch_size(p,total)
        type(shadow_patch),intent(in) :: p
        integer(int64),intent(inout) :: total
        integer :: side,extent(2),base,step(2)
        do side=1,6
            if(.not.p%casts(side))cycle
            call patch_layout(p,side,extent,base,step)
            total=total+product(int(extent,int64))
            if(total>=huge(0))return
        end do
    end subroutine

    subroutine add_patch(s,p,moving,quads,used)
        type(studio_t),intent(in) :: s
        type(shadow_patch),intent(in) :: p
        logical,intent(in) :: moving
        type(render_quad_t),intent(inout) :: quads(:)
        integer,intent(inout) :: used
        integer :: side
        logical :: transform
        real(dp),allocatable :: deformed(:,:)

        transform=.false.
        if(moving.and.p%variant>0)transform=transformed(s,p%kind,p%variant)
        if(p%slot>0.and.allocated(s%deformation%draft))deformed=transpose(s%deformation%draft%members(p%slot)%wire)
        do side=1,6
            if(.not.p%casts(side))cycle
            if(p%variant==0)then
                call grid(s%tool%grid%points)
            else if(p%slot<0)then
                call grid(s%knot_drag_grid%points)
            else if(allocated(deformed))then
                call grid(deformed)
            else if(p%slot>0)then
                call grid(s%control_dependency_source%grids(p%slot)%points)
            else if(p%refined)then
                call grid(s%display_cache%ranks(p%kind)%entries(p%variant)%grids(side)%points)
            else
                call grid(s%document%scene%catalog(p%kind)%entries(p%variant)%patch%points)
            end if
        end do

    contains
        subroutine grid(points)
            real(dp),intent(in) :: points(:,:)
            integer :: i,j,base,step(2),extent(2),offsets(4),node
            call patch_layout(p,side,extent,base,step)
            offsets=[0,step(1),step(2),sum(step)]
            offsets=offsets(quad_perimeter)
            do j=0,extent(2)-1
                do i=0,extent(1)-1
                    node=base+i*step(1)+j*step(2)
                    used=used+1
                    associate(q=>quads(used))
                        q%kind=p%kind
                        q%object=p%variant
                        q%part=0
                        q%face=side
                        q%cell=1+i+j*extent(1)
                        q%xyz=points(:,node+offsets)
                        if(transform)call move_quad(s,q)
                    end associate
                end do
            end do
        end subroutine
    end subroutine

    subroutine move_quad(s,q)
        type(studio_t),intent(in) :: s
        type(render_quad_t),intent(inout) :: q
        integer :: i
        do i=1,4
            q%xyz(:,i)=preview_transform(s%transform_drag,q%xyz(:,i))
        end do
    end subroutine

    subroutine visible_blocks(s,sources,moving,blocks,total)
        type(studio_t),intent(in) :: s
        type(visibility_sources),intent(in) :: sources
        logical,intent(in) :: moving
        type(mesh_block),allocatable,intent(out) :: blocks(:)
        integer(int64),intent(inout) :: total
        integer :: id,part,n,axis,i,side,base,step(2),extent(2),field_id
        type(frame_t) :: frame
        real(dp) :: coordinate
        real(dp),allocatable :: world(:,:)

        n=0
        do id=1,size(sources%meshes)
            if(sources%meshes(id))n=n+size(s%document%meshes(id)%parts)
        end do
        allocate(blocks(n))
        if(n==0)return
        field_id=active_field_mesh(s)
        call mesh_section_position(s,frame,axis,coordinate)
        n=0
        do id=1,size(sources%meshes)
            if(.not.sources%meshes(id))cycle
            call mesh_hidden_sides(s,id,moving,blocks(n+1:n+size(s%document%meshes(id)%parts))%hidden_sides)
            do part=1,size(s%document%meshes(id)%parts)
                n=n+1
                associate(b=>blocks(n),mesh=>s%document%meshes(id),piece=>s%document%meshes(id)%parts(part))
                    if(id/=field_id.and.mesh_overlays_patch(s,mesh%kind,piece%variant))cycle
                    b%id=id
                    b%part=part
                    if(id==field_id)b%deformed=allocated(s%document%field_view%parts(part)%displacement)
                    b%moving=.false.
                    if(moving)b%moving=transformed(s,mesh%kind,piece%variant)
                    if(mesh%kind==2)then
                        total=total+size(piece%cells,1,kind=int64)
                    else
                        call mesh_volume_limits(s,piece%samples,b%lower,b%upper)
                        if(axis>0)then
                            world=mesh_world_points(s,piece,b%moving,part,b%deformed)
                            call build_mesh_section(world,world,piece%cells,piece%samples,b%lower,b%upper, &
                                frame,coordinate,s%section%positive,.true.,b%faces,hidden_sides=b%hidden_sides)
                        end if
                        if(allocated(b%faces))then
                            do i=1,size(b%faces)
                                total=total+merge(1,b%faces(i)%count,b%faces(i)%count==4)
                            end do
                        else
                            do side=1,6
                                if(btest(b%hidden_sides,side-1))cycle
                                call mesh_boundary_cells(piece%samples,b%lower,b%upper,side,base,step,extent)
                                total=total+product(int(extent,int64))
                                if(total>=huge(0))return
                            end do
                        end if
                    end if
                    if(total>=huge(0))return
                end associate
            end do
        end do
    end subroutine

    subroutine add_mesh(s,b,quads,used)
        type(studio_t),intent(in) :: s
        type(mesh_block),intent(in) :: b
        type(render_quad_t),intent(inout) :: quads(:)
        integer,intent(inout) :: used
        integer :: side,i,j,base,step(2),extent(2),cell,first

        first=used+1
        associate(mesh=>s%document%meshes(b%id),piece=>s%document%meshes(b%id)%parts(b%part))
            if(mesh%kind==2)then
                do cell=1,size(piece%cells,1)
                    call element(1,piece%cells(cell,quad_perimeter))
                end do
            else if(allocated(b%faces))then
                do i=1,size(b%faces)
                    call add_section(b%faces(i),quads,used)
                end do
            else
                do side=1,6
                    if(btest(b%hidden_sides,side-1))cycle
                    call mesh_boundary_cells(piece%samples,b%lower,b%upper,side,base,step,extent)
                    do j=0,extent(2)-1
                        do i=0,extent(1)-1
                            cell=base+i*step(1)+j*step(2)
                            call element(side,piece%cells(cell,mesh_hex_faces(:,side)))
                        end do
                    end do
                end do
            end if
        end associate
        quads(first:used)%kind=4
        quads(first:used)%object=b%id
        quads(first:used)%part=b%part
    contains
        subroutine element(face,corners)
            integer,intent(in) :: face,corners(4)
            used=used+1
            associate(q=>quads(used),points=>s%document%meshes(b%id)%parts(b%part)%points)
                q%face=face
                q%cell=cell
                if(size(points,2)==2)q%xyz(3,:)=0
                q%xyz(:size(points,2),:)=transpose(points(corners,:))
                if(b%deformed)q%xyz=q%xyz+s%document%field_view%parts(b%part)%displacement(:,corners)
                if(b%moving)call move_quad(s,q)
            end associate
        end subroutine
    end subroutine

    subroutine add_section(face,quads,used)
        type(mesh_section_face),intent(in) :: face
        type(render_quad_t),intent(inout) :: quads(:)
        integer,intent(inout) :: used
        integer :: i,n
        real(dp) :: center(3)

        n=face%count
        if(n==4)then
            used=used+1
            quads(used)%xyz=face%points(:,:4)
            quads(used)%face=face%side
            quads(used)%cell=face%cell
            return
        end if
        ! A cut can leave a non-quadrilateral polygon. Partition it into corner
        ! quads using the face center and edge midpoints, retaining the cell ID.
        center=sum(face%points(:,:n),dim=2)/n
        do i=1,n
            used=used+1
            associate(q=>quads(used),v=>face%points)
                q%face=face%side
                q%cell=face%cell
                q%xyz(:,1)=v(:,i)
                q%xyz(:,2)=0.5_dp*(v(:,i)+v(:,mod(i,n)+1))
                q%xyz(:,3)=center
                q%xyz(:,4)=0.5_dp*(v(:,i)+v(:,modulo(i-2,n)+1))
            end associate
        end do
    end subroutine

end module forcad_studio_visibility
