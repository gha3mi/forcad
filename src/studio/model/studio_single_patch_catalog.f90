submodule (studio_single_patch) studio_single_patch_catalog
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
    use studio_forcad, only: describe_patch, copy_native_patch, translate_patch
    use studio_link_recipe_types, only: joined_face_operation
    use studio_sample_geometry, only: sample_name, make_sample_patch
    implicit none(type, external)

contains

    module procedure initialize_studio_patch_catalog

        if(catalog%template_revision==0_int64)catalog%template_revision=next_patch_revision()
    end procedure initialize_studio_patch_catalog

    module procedure allocate_studio_patch_catalog
        integer :: kind,variant

        staged%selection=selection
        do kind=1,3
            allocate(staged%catalogs(kind)%entries(counts(kind)),stat=status)
            if(status/=0)return
            do variant=1,counts(kind)
                staged%catalogs(kind)%entries(variant)=patch_entry(patch_id=variant,removed=.true.)
            end do
        end do
    end procedure allocate_studio_patch_catalog

    module procedure move_studio_patch_catalog
        integer :: kind

        do kind=1,size(source%catalogs)
            call move_alloc(source%catalogs(kind)%entries,destination%catalogs(kind)%entries)
        end do
        call move_alloc(source%undo_history,destination%undo_history)
        call move_alloc(source%history_project,destination%history_project)
        destination%selection=source%selection
        destination%undo_count=source%undo_count
        destination%undo_floor=source%undo_floor
        destination%template_revision=source%template_revision
        source%selection=builtin_samples
        source%undo_count=0
        source%undo_floor=0_int64
        source%template_revision=0_int64
    end procedure move_studio_patch_catalog

    module procedure stage_studio_patch
        type(patch_entry) :: candidate

        error='The project contains invalid geometry for '//name//'.'
        candidate%patch_id=variant
        candidate%dimension=kind
        candidate%name=name
        candidate%resolution=resolution
        candidate%resolution(:kind)=min(resolution(:kind),merge(curve_samples,tensor_samples,kind==1))
        call move_alloc(geometry,candidate%geometry)
        if(.not.refresh_patch_metadata(candidate))return
        if(.not.can_sample_patch(candidate,sampled))return
        call move_patch_entry(candidate,staged%catalogs(kind)%entries(variant))
        error=''
    end procedure stage_studio_patch

    module procedure studio_patch_is_staged

        available=.false.
        if(kind<1.or.kind>3.or.variant<1)return
        if(variant>size(staged%catalogs(kind)%entries))return
        available=.not.staged%catalogs(kind)%entries(variant)%removed
    end procedure studio_patch_is_staged

    module procedure install_studio_patch_catalog
        integer :: kind,variant

        if(present(catalog))then
            call install(catalog)
        else
            call install(default_catalog)
        end if

    contains

        subroutine install(owner)
            type(studio_patch_catalog), intent(inout) :: owner

            ! A pending edit must not match a template in a different document.
            owner%template_revision=next_patch_revision()
            do kind=1,3
                call move_alloc(staged%catalogs(kind)%entries,owner%catalogs(kind)%entries)
                if(.not.allocated(owner%catalogs(kind)%entries))cycle
                do variant=1,size(owner%catalogs(kind)%entries)
                    if(owner%catalogs(kind)%entries(variant)%removed)cycle
                    call advance_patch_revision(owner%catalogs(kind)%entries(variant))
                end do
            end do
            owner%selection=staged%selection
            call rebind_loaded_links(owner)
            call clear_patch_history(owner)
            owner%undo_floor=revision_clock
        end subroutine install
    end procedure install_studio_patch_catalog

    subroutine rebind_loaded_links(catalog)
        type(studio_patch_catalog),intent(inout) :: catalog
        integer :: kind,id,i,source_rank,source_id
        do kind=1,3
            if(.not.allocated(catalog%catalogs(kind)%entries))cycle
            do id=1,size(catalog%catalogs(kind)%entries)
                associate(link=>catalog%catalogs(kind)%entries(id)%link)
                    if(.not.allocated(link%profiles))cycle
                    do i=1,size(link%profiles)
                        associate(ref=>link%profiles(i))
                            if(ref%lineage/=0_int64)cycle
                            source_rank=ref%target%rank
                            source_id=ref%target%id
                            ref%lineage=single_patch_lineage(catalog,source_rank,source_id)
                            if(ref%revision==0_int64)ref%revision=single_patch_revision(source_rank,source_id,catalog)
                        end associate
                    end do
                end associate
            end do
        end do
    end subroutine rebind_loaded_links

    module procedure studio_patch_resolution

        if(present(catalog))then
            resolution=catalog_patch_resolution(catalog,kind,variant)
        else
            resolution=catalog_patch_resolution(default_catalog,kind,variant)
        end if
    end procedure studio_patch_resolution

    function catalog_patch_resolution(catalog,kind,variant) result(resolution)
        type(studio_patch_catalog), intent(in) :: catalog
        integer, intent(in) :: kind,variant
        integer :: resolution(3)

        resolution=0
        if(.not.catalog%patch_available(kind,variant))return
        if(allocated(catalog%catalogs(kind)%entries))resolution=catalog%catalogs(kind)%entries(variant)%resolution
    end function catalog_patch_resolution

    module procedure set_active_patch

        if(present(catalog))then
            if (catalog%patch_available(kind,patch_id)) catalog%selection(kind)=patch_id
        else
            if (default_catalog%patch_available(kind,patch_id)) default_catalog%selection(kind)=patch_id
        end if
    end procedure set_active_patch

    module procedure active_patch_id

        patch_id=0
        if (kind<1.or.kind>size(default_catalog%selection)) return
        if(present(catalog))then
            patch_id=catalog%selection(kind)
        else
            patch_id=default_catalog%selection(kind)
        end if
    end procedure active_patch_id

    module procedure single_patch_count

        if(present(catalog))then
            number=catalog%patch_count(kind)
        else
            number=default_catalog%patch_count(kind)
        end if
    end procedure single_patch_count

    module procedure catalog_patch_count

        number=0
        if (kind<1.or.kind>size(catalog%catalogs)) return
        number=builtin_samples
        if (allocated(catalog%catalogs(kind)%entries)) number=size(catalog%catalogs(kind)%entries)
    end procedure catalog_patch_count

    module procedure single_patch_available

        if(present(catalog))then
            available=catalog%patch_available(kind,variant)
        else
            available=default_catalog%patch_available(kind,variant)
        end if
    end procedure single_patch_available

    module procedure catalog_patch_available

        available=.false.
        if(variant<1.or.variant>catalog%patch_count(kind))return
        available=.true.
        if(allocated(catalog%catalogs(kind)%entries))available=.not.catalog%catalogs(kind)%entries(variant)%removed
    end procedure catalog_patch_available

    module procedure single_patch_revision


        if(present(catalog))then
            revision=catalog%patch_revision(kind,variant)
        else
            revision=default_catalog%patch_revision(kind,variant)
        end if
    end procedure single_patch_revision

    module procedure single_patch_lineage
        lineage=0_int64
        if(.not.catalog%patch_available(kind,variant))return
        if(.not.allocated(catalog%catalogs(kind)%entries))return
        lineage=catalog%catalogs(kind)%entries(variant)%lineage
    end procedure single_patch_lineage

    module procedure single_patch_link
        if(single_patch_lineage(catalog,kind,variant)<=0_int64)return
        recipe=catalog%catalogs(kind)%entries(variant)%link
    end procedure single_patch_link

    module procedure stage_catalog_link
        status=1
        if(.not.catalog%patch_available(kind,variant))return
        if(.not.allocated(catalog%catalogs(kind)%entries))return
        if(present(check_cycle))then
            if(check_cycle)then
                if(link_would_cycle(catalog,kind,variant,recipe,loading=.true.))return
            end if
        end if
        associate(entry=>catalog%catalogs(kind)%entries(variant))
            if(allocated(entry%link%profiles))return
            entry%link=recipe
        end associate
        status=0
    end procedure stage_catalog_link

    module procedure read_joined_extension_source
        source=0
        side=0
        if(single_patch_lineage(catalog,3,id)<=0_int64)return
        associate(link=>catalog%catalogs(3)%entries(id)%link)
            if(link%operation/=joined_face_operation.or..not.allocated(link%profiles))return
            if(size(link%profiles)/=1)return
            source=link%profiles(1)%target%id
            side=link%extension_side
        end associate
    end procedure read_joined_extension_source

    module procedure joined_extension_participant
        integer :: i
        integer(int64) :: lineage

        attached=.false.
        lineage=single_patch_lineage(catalog,3,id)
        if(lineage<=0_int64)return
        do i=1,size(catalog%catalogs(3)%entries)
            associate(entry=>catalog%catalogs(3)%entries(i))
                if(entry%removed.or.entry%link%operation/=joined_face_operation)cycle
                if(.not.allocated(entry%link%profiles))cycle
                if(i==id)then
                    attached=.true.
                    return
                end if
                if(any(entry%link%profiles%lineage==lineage.and.entry%link%profiles%target%id==id))then
                    attached=.true.
                    return
                end if
            end associate
        end do
    end procedure joined_extension_participant

    module procedure link_would_cycle
        logical,allocatable :: seen(:)
        integer,allocatable :: queue(:)
        integer :: offsets(0:3),rank,at,head,tail,j,used
        logical :: staged

        cycle_found=.false.
        if(.not.allocated(recipe%profiles))return
        staged=.false.
        if(present(loading))staged=loading
        offsets=0
        do rank=1,3
            offsets(rank)=offsets(rank-1)
            if(.not.allocated(catalog%catalogs(rank)%entries))cycle
            if(size(catalog%catalogs(rank)%entries)>huge(used)-offsets(rank))then
                cycle_found=.true.
                return
            end if
            offsets(rank)=offsets(rank)+size(catalog%catalogs(rank)%entries)
        end do
        used=offsets(3)
        allocate(seen(used),source=.false.)
        allocate(queue(used))
        head=1
        tail=0
        call enqueue_sources(recipe)
        do while(head<=tail)
            at=queue(head)
            head=head+1
            rank=findloc(at<=offsets(1:),.true.,dim=1)
            j=at-offsets(rank-1)
            if(rank==kind.and.j==id)then
                cycle_found=.true.
                return
            end if
            call enqueue_sources(catalog%catalogs(rank)%entries(j)%link)
        end do
    contains
        subroutine enqueue_sources(link)
            type(linked_recipe_t),intent(in) :: link
            integer :: i,source_rank,source_id,node
            if(.not.allocated(link%profiles))return
            do i=1,size(link%profiles)
                associate(ref=>link%profiles(i))
                    source_rank=ref%target%rank
                    source_id=ref%target%id
                    if(source_rank<1.or.source_rank>3)cycle
                    if(source_id<1.or.source_id>offsets(source_rank)-offsets(source_rank-1))cycle
                    node=offsets(source_rank-1)+source_id
                    if(seen(node))cycle
                    associate(source=>catalog%catalogs(source_rank)%entries(source_id))
                        if(source%removed)cycle
                        if(staged)then
                            if(ref%lineage/=0_int64)cycle
                        else
                            if(ref%lineage<=0_int64.or.ref%lineage/=source%lineage)cycle
                        end if
                    end associate
                    seen(node)=.true.
                    tail=tail+1
                    queue(tail)=node
                end associate
            end do
        end subroutine enqueue_sources
    end procedure link_would_cycle

    module procedure single_patch_mesh_revision

        if(present(catalog))then
            revision=catalog%patch_revision(kind,variant,mesh=.true.)
        else
            revision=default_catalog%patch_revision(kind,variant,mesh=.true.)
        end if
    end procedure single_patch_mesh_revision

    module procedure catalog_patch_revision

        revision=-1_int64
        if(.not.catalog%patch_available(kind,variant))return
        revision=0_int64
        if(allocated(catalog%catalogs(kind)%entries))then
            associate(patch=>catalog%catalogs(kind)%entries(variant))
                revision=patch%revision
                if(present(mesh))then
                    if(mesh)revision=patch%mesh_revision
                end if
            end associate
        end if
        if(revision==0_int64)revision=catalog%template_revision
    end procedure catalog_patch_revision

    module procedure single_patch_name

        if(present(catalog))then
            name=catalog%patch_name(kind,variant)
        else
            name=default_catalog%patch_name(kind,variant)
        end if
    end procedure single_patch_name

    module procedure catalog_patch_name

        name=''
        if (.not.catalog%patch_available(kind,variant)) return
        if (allocated(catalog%catalogs(kind)%entries))then
            if(allocated(catalog%catalogs(kind)%entries(variant)%name))then
                name=catalog%catalogs(kind)%entries(variant)%name
                return
            end if
        end if
        name=sample_name(kind,variant)
    end procedure catalog_patch_name

    module procedure rename_single_patch
        character(:), allocatable :: proposed
        type(patch_entry) :: previous
        integer :: rank,index

        proposed=trim(adjustl(name))
        error='Enter a patch name.'
        if(len(proposed)==0)return
        error='The patch is no longer available.'
        if(present(catalog))then
            call rename(catalog)
        else
            call rename(default_catalog)
        end if

    contains

        subroutine rename(owner)
            type(studio_patch_catalog), intent(inout) :: owner

            if(.not.read_catalog_patch(kind,variant,previous,owner))return
            if(proposed==previous%name)then
                error=''
                return
            end if
            do rank=1,size(owner%catalogs)
                do index=1,owner%patch_count(rank)
                    if(rank==kind.and.index==variant)cycle
                    if(owner%patch_name(rank,index)/=proposed)cycle
                    error='A patch already uses this name.'
                    return
                end do
            end do
            call store_patch_template(previous,owner)
            call record_undo(patch_edit(kind=kind,operation='rename'),owner,error,previous)
            if(len(error)>0)return
            owner%catalogs(kind)%entries(variant)%name=proposed
            error=''
        end subroutine rename
    end procedure rename_single_patch

    module procedure remove_single_patch
        type(patch_entry) :: previous

        error='Built-in templates remain in the project.'
        if(variant<=builtin_samples)return
        error='The patch is no longer available.'
        if(present(catalog))then
            call remove(catalog)
        else
            call remove(default_catalog)
        end if

    contains

        subroutine remove(owner)
            type(studio_patch_catalog), intent(inout) :: owner

            if(.not.read_catalog_patch(kind,variant,previous,owner))return
            call record_undo(patch_edit(kind=kind,operation='patch removal'),owner,error,previous)
            if(len(error)>0)return
            ! Keep patch IDs stable for scene entries, multipatches and earlier edits.
            owner%catalogs(kind)%entries(variant)=patch_entry(patch_id=variant,removed=.true.)
            if(owner%selection(kind)==variant)owner%selection(kind)=builtin_samples
            error=''
        end subroutine remove
    end procedure remove_single_patch

    module procedure remove_single_patches
        type(patch_edit) :: edit,stored
        integer :: i,rank,id

        error=''
        if(size(targets,2)==0)return
        error='A patch is no longer available for deletion.'
        if(size(targets,1)/=2)return
        do i=1,size(targets,2)
            rank=targets(1,i)
            id=targets(2,i)
            if(id<=builtin_samples.or..not.single_patch_available(rank,id,catalog))return
        end do
        edit%kind=targets(1,1)
        edit%operation='patch removal'
        edit%batch_counts=[(catalog%patch_count(rank),rank=1,3)]
        edit%batch_selection=catalog%selection
        call prepare_patch_set_undo(edit,catalog,targets,stored,error)
        if(len(error)>0)return
        call append_patch_undo(catalog,stored)
        do i=1,size(targets,2)
            rank=targets(1,i)
            id=targets(2,i)
            catalog%catalogs(rank)%entries(id)=patch_entry(patch_id=id,removed=.true.)
            if(catalog%selection(rank)==id)catalog%selection(rank)=builtin_samples
        end do
    end procedure remove_single_patches

    module procedure add_single_patch
        type(patch_entry) :: candidate
        character(:), allocatable :: patch_name
        integer :: rank,index,new_variant
        real(rk) :: translation(3)

        variant=0
        patch_name=trim(adjustl(name))
        error='Enter a patch name.'
        if (len(patch_name)==0) return
        if(present(catalog))then
            call add(catalog)
        else
            call add(default_catalog)
        end if

    contains

        subroutine add(owner)
            type(studio_patch_catalog), intent(inout) :: owner

            error='Choose a valid source patch.'
            if (.not.owner%patch_available(kind,source_variant)) return
            do rank=1,size(owner%catalogs)
                do index=1,owner%patch_count(rank)
                    if (owner%patch_name(rank,index)/=patch_name) cycle
                    error='A patch already uses this name.'
                    return
                end do
            end do
            error='ForCAD could not load the source patch.'
            if (.not.read_catalog_patch(kind,source_variant,candidate,owner)) return
            if(present(offset))then
                error='Enter finite lengths for the X, Y and Z placement offsets.'
                if(.not.all(ieee_is_finite(offset)))return
                translation=real(offset,rk)
                if(.not.all(ieee_is_finite(translation)))return
                if(any(translation/=0.0_rk))then
                    call translate_patch(candidate%geometry,translation)
                end if
            end if
            new_variant=owner%patch_count(kind)+1
            candidate%patch_id=new_variant
            candidate%name=patch_name
            error='ForCAD could not sample the new patch.'
            if (.not.can_sample_patch(candidate)) return

            call record_undo(patch_edit(kind=kind,created_patch_id=new_variant, &
                previous_selection=owner%selection(kind),operation='patch creation'),owner,error)
            if(len(error)>0)return
            call advance_patch_revision(candidate)
            call grow_patch_catalog(owner%catalogs(kind),new_variant)
            call move_patch_entry(candidate,owner%catalogs(kind)%entries(new_variant))
            owner%selection(kind)=new_variant
            variant=new_variant
            error=''
        end subroutine add
    end procedure add_single_patch

    module procedure publish_native_patches
        type(patch_entry), allocatable :: batch(:)
        type(patch_edit) :: edit,stored
        integer,allocatable :: targets(:,:)
        integer :: affected,id
        integer :: i,j,rank,counts(3),selection(3)
        logical :: store_undo

        kind=0; variant=0
        error='No native patches were supplied.'
        if(size(geometries)==0.or.size(geometries)/=size(names))return
        if(present(replace_ids))then
            error='Replacement targets must match the supplied patches.'
            if(size(replace_ids)/=size(geometries).or.any(replace_ids<0))return
            allocate(targets(2,count(replace_ids>0)))
        end if
        affected=0
        if(present(link))then
            error='Publish one new linked output at a time.'
            if(size(geometries)/=1.or.present(replace_ids))return
        end if
        if(present(resolutions))then
            error='The display sample counts do not match the imported geometry.'
            if(size(resolutions,1)/=3.or.size(resolutions,2)/=size(geometries))return
        end if
        if(present(catalog))then
            call publish(catalog)
        else
            call publish(default_catalog)
        end if

    contains

        subroutine publish(owner)
            type(studio_patch_catalog), intent(inout) :: owner

            counts=[(owner%patch_count(i),i=1,3)]
            selection=owner%selection
            edit%batch_counts=counts
            edit%batch_selection=selection
            allocate(batch(size(geometries)))
            do i=1,size(geometries)
                error='Missing native geometry for '//trim(names(i))//'.'
                if(.not.allocated(geometries(i)%geometry))return
                rank=native_patch_kind(geometries(i)%geometry)
                if(rank==0)return
                id=0
                if(present(replace_ids))id=replace_ids(i)
                batch(i)%dimension=rank
                if(id>0)then
                    if(rank==3)then
                        error='A replacement would change a face used by a linked extension.'
                        if(joined_extension_participant(owner,id))return
                    end if
                    error='Select each existing replacement patch only once.'
                    if(id>edit%batch_counts(rank))return
                    if(any(targets(1,:affected)==rank.and.targets(2,:affected)==id))return
                    affected=affected+1
                    targets(:,affected)=[rank,id]
                    batch(i)%name=single_patch_name(rank,id,owner)
                    batch(i)%lineage=single_patch_lineage(owner,rank,id)
                else
                    counts(rank)=counts(rank)+1
                    id=counts(rank)
                    batch(i)%name=available_patch_name(trim(names(i)),batch(:i-1),owner)
                end if
                selection(rank)=id
                batch(i)%patch_id=id
                if(present(link))batch(i)%link=link
                if(present(resolutions))batch(i)%resolution(:rank)=resolutions(:rank,i)
                call copy_native_patch(geometries(i)%geometry,batch(i)%geometry)
                error='ForCAD could not validate '//batch(i)%name//'.'
                if(.not.refresh_patch_metadata(batch(i)))return
                if(.not.can_sample_patch(batch(i)))return
            end do

            store_undo=.true.
            if(present(record))store_undo=record
            kind=batch(size(batch))%dimension
            variant=batch(size(batch))%patch_id
            if(store_undo)then
                edit%kind=kind
                edit%operation='geometry import'
                if(present(operation))edit%operation=operation
                if(affected>0)then
                    call prepare_patch_set_undo(edit,owner,targets,stored,error)
                    if(len(error)==0)call append_patch_undo(owner,stored)
                else
                    call record_undo(edit,owner,error)
                end if
                if(len(error)>0)then
                    kind=0
                    variant=0
                    return
                end if
            end if
            do rank=1,3
                if(counts(rank)>edit%batch_counts(rank))call grow_patch_catalog(owner%catalogs(rank),counts(rank))
                do j=1,size(batch)
                    if(batch(j)%dimension/=rank)cycle
                    call advance_patch_revision(batch(j))
                    call move_patch_entry(batch(j),owner%catalogs(rank)%entries(batch(j)%patch_id))
                end do
            end do
            owner%selection=selection
            error=''
        end subroutine publish
    end procedure publish_native_patches

    subroutine grow_patch_catalog(group,count)
        type(patch_catalog), intent(inout) :: group
        integer, intent(in) :: count
        type(patch_entry), allocatable :: grown(:)
        integer :: i

        allocate(grown(count))
        if(allocated(group%entries))then
            do i=1,size(group%entries)
                call move_patch_entry(group%entries(i),grown(i))
            end do
        end if
        call move_alloc(grown,group%entries)
    end subroutine grow_patch_catalog

    module procedure available_patch_name
        character(:), allocatable :: base
        character(16) :: suffix
        integer :: serial,rank,index

        base=requested
        if(len(base)==0)base='Imported patch'
        serial=1
        candidate: do
            name=base
            if(serial>1)then
                write(suffix,'(i0)')serial
                name=base//' ('//trim(suffix)//')'
            end if
            serial=serial+1
            do rank=1,3
                do index=1,single_patch_count(rank,catalog)
                    if(name==single_patch_name(rank,index,catalog))cycle candidate
                end do
            end do
            do index=1,size(batch)
                if(name==batch(index)%name)cycle candidate
            end do
            return
        end do candidate
    end procedure available_patch_name

    module procedure resolve_patch_snapshot
        integer::index

        index=active_patch_id(kind,catalog)
        if(present(patch_id))index=patch_id
        valid=copy_patch_snapshot(kind,index,patch,catalog)
    end procedure resolve_patch_snapshot

    module procedure copy_patch_snapshot

        if (present(catalog)) then
            valid=read_catalog_patch(kind,variant,patch,catalog)
        else
            valid=read_catalog_patch(kind,variant,patch,default_catalog)
        end if
    end procedure copy_patch_snapshot

    module procedure read_catalog_patch

        valid=.false.
        if (.not.catalog%patch_available(kind,variant)) return
        if (allocated(catalog%catalogs(kind)%entries)) then
            if (allocated(catalog%catalogs(kind)%entries(variant)%geometry)) then
                patch=catalog%catalogs(kind)%entries(variant)
                valid=.true.
                return
            end if
        end if
        valid=make_template_patch(kind,variant,patch)
    end procedure read_catalog_patch

    module procedure store_patch_template

        associate(rank_catalog=>catalog%catalogs(patch%dimension))
            if (.not.allocated(rank_catalog%entries)) allocate(rank_catalog%entries(builtin_samples))
            if (.not.allocated(rank_catalog%entries(patch%patch_id)%geometry)) rank_catalog%entries(patch%patch_id)=patch
        end associate
    end procedure store_patch_template

    module procedure copy_single_patch_geometry
        type(patch_entry) :: patch

        if(.not.copy_patch_snapshot(kind,variant,patch,catalog))return
        call move_alloc(patch%geometry,geometry)
    end procedure copy_single_patch_geometry

    logical function make_template_patch(kind,sample_index,patch) result(valid)
        integer, intent(in) :: kind,sample_index
        type(patch_entry), intent(out) :: patch

        patch%dimension=kind
        patch%patch_id=sample_index
        patch%name=sample_name(kind,sample_index)
        call make_sample_patch(kind,sample_index,patch%geometry)
        valid=refresh_patch_metadata(patch)
    end function make_template_patch

    module procedure refresh_patch_metadata

        valid=.false.
        if (.not.allocated(patch%geometry)) return
        valid=describe_patch(patch%geometry,patch%dimension,patch%degree,patch%controls,patch%axes,patch%bounds)
    end procedure refresh_patch_metadata

end submodule studio_single_patch_catalog
