! World geometry for ray queries. Never use projected or camera-culled objects here.
module studio_visibility
    use, intrinsic :: iso_fortran_env, only: int64
    use forcad, only: coordinate_frame
    use forcad_visibility, only: visibility_quad,visibility_storage
    use studio_system_memory, only: operation_memory_budget,memory_limit_message
    use forcad_utils, only: quad_perimeter
    use studio_display_cache, only: viewport_shadow_cache,visibility_sources,shadow_patch
    use studio_state, only: studio_t,dp,studio_mesh_count,scene_patch_drawn,mesh_layer
    use studio_scene, only: effective_material
    use studio_materials, only: studio_material
    use studio_display_refinement, only: display_grid_current
    use studio_knot_interaction, only: knot_edit_in_progress
    use studio_multipatch_collection, only: multipatch_contains
    use studio_viewport_transform, only: transform_drag_matches
    use studio_viewport_primitives, only: preview_transform
    use studio_viewport_camera, only: mesh_drawable,mesh_volume_limits,viewport_thread_count
    use studio_viewport_mesh, only: mesh_covered_patches,mesh_section_position,mesh_world_points,mesh_overlays_patch
    use studio_mesh_section, only: mesh_section_face,build_mesh_section,mesh_boundary_cells,mesh_hex_faces
    implicit none(type,external)
    private
    public :: prepare_visibility

    ! Keep short builds synchronous to avoid a second frame on small models.
    integer,parameter :: background_faces=250000

    type :: mesh_block
        integer :: id=0,part,lower(3),upper(3)
        logical :: moving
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
        type(visibility_quad),allocatable :: quads(:)
        type(mesh_block),allocatable :: blocks(:)
        integer(int64) :: total,needed,budget
        integer,allocatable :: offset(:)
        integer :: i,used,status,threads,written
        logical :: moving,recycle,defer

        ok=.false.
        defer=.false.
        if(present(background))defer=background
        if(defer.and.associated(s%display_cache%rays))return
        moving=transform_drag_matches(s)
        call visible_sources(s,moving,sources)
        ! Recheck the source key even after a worker completion. A project
        ! change or geometry edit may have overtaken the detached build.
        if(unchanged(cache%sources,sources))then
            call result()
            return
        end if
        if(allocated(cache%error))deallocate(cache%error)

        allocate(offset(0:sources%count),stat=status)
        if(status/=0)then
            call reject('Could not allocate ray patch ranges. Free memory or hide objects.')
            return
        end if
        total=0
        offset(0)=0
        do i=1,sources%count
            call patch_size(sources%patches(i),total)
            if(total>=huge(0))exit
            offset(i)=int(total)
        end do
        if(total<huge(0))call visible_blocks(s,sources,moving,blocks,total)
        needed=visibility_storage(total)
        if(needed==huge(needed))then
            call reject('Too many quads for the ray index. Hide objects or reduce detail.')
            return
        end if

        ! Camera motion reuses the whole index above. With a matching face count
        ! a geometry edit rewrites its native storage without a second face array.
        recycle=total>0.and.cache%index%count()==total
        if(.not.recycle)call cache%index%clear()
        if(present(max_bytes))then
            budget=max_bytes
        else if(recycle.or.total==0)then
            budget=needed
        else
            budget=operation_memory_budget()
        end if
        if(needed>budget)then
            call reject(memory_limit_message('Ray index',needed,budget)//' Hide objects or reduce detail.')
            return
        end if
        if(recycle)then
            call cache%index%take_faces(quads)
        else
            allocate(quads(total),stat=status)
            if(status/=0)then
                call reject('Could not allocate ray geometry. Free memory or hide objects.')
                return
            end if
        end if
        ! Fixed slices preserve scene order and keep the full index build
        ! independent of thread scheduling. Live edit data stays on the UI thread.
        threads=viewport_thread_count(sources%count,8)
        used=0
        !$omp parallel do default(none) if(threads>1.and.offset(sources%count)>=background_faces.and..not.sources%live) &
        !$omp num_threads(threads) schedule(static) shared(s,sources,moving,quads,offset) private(written) reduction(+:used)
        do i=1,sources%count
            written=0
            call add_patch(s,sources%patches(i),moving,quads(offset(i-1)+1:offset(i)),written)
            used=used+written
        end do
        !$omp end parallel do
        deallocate(offset)
        do i=1,size(blocks)
            if(blocks(i)%id/=0)call add_mesh(s,blocks(i),quads,used)
        end do
        if(used/=total)then
            call reject('The ray face count does not match the visible geometry.')
            return
        end if
        cache%sources=sources
        call move_alloc(quads,cache%pending)
        ! A live drag has no reusable source key. Deferring it would schedule
        ! another build on every completion, even without mouse input.
        if(defer.and.total>=background_faces.and..not.sources%live)return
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
            cache%sources=visibility_sources()
            if(present(warning))warning=message
        end subroutine
    end subroutine

    logical function unchanged(a,b) result(same)
        type(visibility_sources),intent(in) :: a,b
        integer :: i

        same=.false.
        if(.not.allocated(a%meshes).or.a%live.or.b%live)return
        if(a%document/=b%document.or.a%mesh_generation/=b%mesh_generation.or.a%count/=b%count)return
        if(size(a%meshes)/=size(b%meshes))return
        if(any(a%meshes.neqv.b%meshes).or.any(a%layer/=b%layer).or.a%section/=b%section)return
        if((a%positive.neqv.b%positive).or.(a%exact.neqv.b%exact).or.a%cut/=b%cut.or.any(a%plane/=b%plane))return
        do i=1,a%count
            associate(x=>a%patches(i),y=>b%patches(i))
                if(x%kind/=y%kind.or.x%variant/=y%variant.or.x%revision/=y%revision)return
                if(any(x%casts.neqv.y%casts).or.any(x%counts/=y%counts).or.(x%refined.neqv.y%refined))return
            end associate
        end do
        same=.true.
    end function

    subroutine visible_sources(s,moving,sources)
        type(studio_t),intent(in) :: s
        logical,intent(in) :: moving
        type(visibility_sources),intent(out) :: sources
        integer :: id,kind,n,side,part
        integer,allocatable :: edits(:,:)
        logical,allocatable :: covered(:,:)
        type(studio_material) :: material
        type(coordinate_frame) :: frame

        sources%document=s%document%document_revision
        sources%live=moving
        allocate(sources%meshes(studio_mesh_count(s)),source=.false.)
        if(s%display%meshes.and.s%mesh_shaded)then
            do id=1,size(sources%meshes)
                associate(mesh=>s%document%meshes(id))
                    if(mesh%kind<2)cycle
                    if(.not.mesh_drawable(s,id))cycle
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
                        else if(display_grid_current(s,kind,id))then
                            p%refined=.true.
                            p%counts=s%display_cache%ranks(kind)%entries(id)%counts
                        end if
                    end associate
                    sources%count=sources%count+1
                end do
            end do
        end if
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
        type(visibility_quad),intent(inout) :: quads(:)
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
        type(visibility_quad),intent(inout) :: q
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
        integer :: id,part,n,axis,i,side,base,step(2),extent(2)
        type(coordinate_frame) :: frame
        real(dp) :: coordinate
        real(dp),allocatable :: world(:,:)

        n=0
        do id=1,size(sources%meshes)
            if(sources%meshes(id))n=n+size(s%document%meshes(id)%parts)
        end do
        allocate(blocks(n))
        if(n==0)return
        call mesh_section_position(s,frame,axis,coordinate)
        n=0
        do id=1,size(sources%meshes)
            if(.not.sources%meshes(id))cycle
            do part=1,size(s%document%meshes(id)%parts)
                n=n+1
                associate(b=>blocks(n),mesh=>s%document%meshes(id),piece=>s%document%meshes(id)%parts(part))
                    if(mesh_overlays_patch(s,mesh%kind,piece%variant))cycle
                    b%id=id
                    b%part=part
                    b%moving=.false.
                    if(moving)b%moving=transformed(s,mesh%kind,piece%variant)
                    if(mesh%kind==2)then
                        total=total+size(piece%cells,1,kind=int64)
                    else
                        call mesh_volume_limits(s,piece%samples,b%lower,b%upper)
                        if(axis>0)then
                            world=mesh_world_points(s,piece,b%moving)
                            call build_mesh_section(world,world,piece%cells,piece%samples,b%lower,b%upper, &
                                frame,coordinate,s%section%positive,.true.,b%faces)
                        end if
                        if(allocated(b%faces))then
                            do i=1,size(b%faces)
                                total=total+merge(1,b%faces(i)%count,b%faces(i)%count==4)
                            end do
                        else
                            do side=1,6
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
        type(visibility_quad),intent(inout) :: quads(:)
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
                if(b%moving)call move_quad(s,q)
            end associate
        end subroutine
    end subroutine

    subroutine add_section(face,quads,used)
        type(mesh_section_face),intent(in) :: face
        type(visibility_quad),intent(inout) :: quads(:)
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

end module studio_visibility
