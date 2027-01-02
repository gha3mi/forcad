submodule (forcad_studio_patch) forcad_studio_patch_catalog
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
    use forcad_studio_core_data, only: describe_patch, copy_native_patch
    use forcad_studio_core_edits, only: translate_patch
    use forcad_studio_sample_geometry, only: sample_name, make_sample_patch
    implicit none(type, external)

contains

    module procedure catalog_initialize

        if(catalog%template_revision==0_int64)catalog%template_revision=next_patch_revision()
    end procedure catalog_initialize

    module procedure catalog_allocate_entries
        integer :: kind,variant

        staged%selection=selection
        do kind=1,3
            allocate(staged%catalogs(kind)%entries(counts(kind)),stat=status)
            if(status/=0)return
            do variant=1,counts(kind)
                staged%catalogs(kind)%entries(variant)=patch_entry(patch_id=variant,removed=.true.)
            end do
        end do
    end procedure catalog_allocate_entries

    module procedure catalog_move_to
        integer :: kind

        do kind=1,size(source%catalogs)
            call move_alloc(source%catalogs(kind)%entries,destination%catalogs(kind)%entries)
        end do
        call move_alloc(source%design,destination%design)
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
    end procedure catalog_move_to

    module procedure catalog_stage
        type(patch_entry) :: candidate

        error='The project contains invalid geometry for '//name//'.'
        candidate%patch_id=variant
        candidate%dimension=kind
        candidate%name=name
        candidate%resolution=resolution
        call move_alloc(geometry,candidate%geometry)
        if(.not.refresh_patch_metadata(candidate))return
        if(.not.can_sample_patch(candidate,sampled))return
        call move_patch_entry(candidate,staged%catalogs(kind)%entries(variant))
        error=''
    end procedure catalog_stage

    module procedure catalog_is_staged

        available=.false.
        if(kind<1.or.kind>3.or.variant<1)return
        if(variant>size(staged%catalogs(kind)%entries))return
        available=.not.staged%catalogs(kind)%entries(variant)%removed
    end procedure catalog_is_staged

    module procedure catalog_install
        integer :: kind,variant,id

        ! A pending edit must not match a template in a different document.
        call move_alloc(staged%design,catalog%design)
        catalog%template_revision=next_patch_revision()
        do kind=1,3
            call move_alloc(staged%catalogs(kind)%entries,catalog%catalogs(kind)%entries)
            if(.not.allocated(catalog%catalogs(kind)%entries))cycle
            do variant=1,size(catalog%catalogs(kind)%entries)
                if(catalog%catalogs(kind)%entries(variant)%removed)cycle
                call advance_patch_revision(catalog%catalogs(kind)%entries(variant))
                if(.not.allocated(catalog%design))cycle
                id=catalog%design%handles(kind,variant)
                if(id>0)catalog%design%links(id)%stamp=catalog%patch_revision(kind,variant,mesh=.true.)
            end do
        end do
        catalog%selection=staged%selection
        call catalog%clear_history()
        catalog%undo_floor=revision_clock
    end procedure catalog_install

    module procedure catalog_patch_resolution

        resolution=0
        if(.not.catalog%patch_available(kind,variant))return
        if(allocated(catalog%catalogs(kind)%entries))resolution=catalog%catalogs(kind)%entries(variant)%resolution
    end procedure catalog_patch_resolution

    module procedure catalog_set_active

        if (catalog%patch_available(kind,patch_id)) catalog%selection(kind)=patch_id
    end procedure catalog_set_active

    module procedure catalog_patch_count

        number=0
        if (kind<1.or.kind>size(catalog%catalogs)) return
        number=builtin_samples
        if (allocated(catalog%catalogs(kind)%entries)) number=size(catalog%catalogs(kind)%entries)
    end procedure catalog_patch_count

    module procedure catalog_patch_available

        available=.false.
        if(variant<1.or.variant>catalog%patch_count(kind))return
        available=.true.
        if(allocated(catalog%catalogs(kind)%entries))available=.not.catalog%catalogs(kind)%entries(variant)%removed
    end procedure catalog_patch_available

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

    module procedure catalog_rename
        character(:), allocatable :: proposed
        type(patch_entry) :: previous
        integer :: rank,index

        proposed=trim(adjustl(name))
        error='Enter a patch name.'
        if(len(proposed)==0)return
        error='The patch is no longer available.'
        if(.not.read_catalog_patch(kind,variant,previous,catalog))return
        if(proposed==previous%name)then
            error=''
            return
        end if
        do rank=1,size(catalog%catalogs)
            do index=1,catalog%patch_count(rank)
                if(rank==kind.and.index==variant)cycle
                if(catalog%patch_name(rank,index)/=proposed)cycle
                error='A patch already uses this name.'
                return
            end do
        end do
        call store_patch_template(previous,catalog)
        call record_undo(patch_edit(kind=kind,operation='rename'),catalog,error,previous)
        if(len(error)>0)return
        catalog%catalogs(kind)%entries(variant)%name=proposed
        error=''
    end procedure catalog_rename

    module procedure catalog_remove
        integer :: targets(2,1)
        error='Built-in templates remain in the project.'
        if(variant<=builtin_samples)return
        targets(:,1)=[kind,variant]
        call catalog%remove_many(targets,error)
    end procedure catalog_remove

    module procedure catalog_remove_many
        type(patch_edit) :: edit,stored
        integer :: i,rank,id

        error=''
        if(size(targets,2)==0)return
        error='A patch is no longer available for deletion.'
        if(size(targets,1)/=2)return
        do i=1,size(targets,2)
            rank=targets(1,i)
            id=targets(2,i)
            if(id<=builtin_samples.or..not.catalog%patch_available(rank,id))return
        end do
        edit%kind=targets(1,1)
        edit%operation='patch removal'
        edit%batch_counts=[(catalog%patch_count(rank),rank=1,3)]
        edit%batch_selection=catalog%selection
        call prepare_patch_set_undo(edit,catalog,targets,stored,error)
        if(len(error)>0)return
        call freeze_removed(catalog,targets,stored,error)
        if(len(error)>0)then
            call release_patch_undo(stored)
            return
        end if
        call append_patch_undo(catalog,stored)
        do i=1,size(targets,2)
            rank=targets(1,i)
            id=targets(2,i)
            catalog%catalogs(rank)%entries(id)=patch_entry(patch_id=id,removed=.true.)
            if(catalog%selection(rank)==id)catalog%selection(rank)=builtin_samples
        end do
    end procedure catalog_remove_many

    module procedure catalog_add
        type(patch_entry) :: candidate
        character(:), allocatable :: patch_name
        integer :: rank,index,new_variant
        real(rk) :: translation(3)
        type(dimension_edit) :: edit
        type(history_blob) :: blob
        integer :: feature

        variant=0
        patch_name=trim(adjustl(name))
        error='Enter a patch name.'
        if (len(patch_name)==0) return
        error='Choose a valid source patch.'
        if (.not.catalog%patch_available(kind,source_variant)) return
        do rank=1,size(catalog%catalogs)
            do index=1,catalog%patch_count(rank)
                if (catalog%patch_name(rank,index)/=patch_name) cycle
                error='A patch already uses this name.'
                return
            end do
        end do
        error='ForCAD could not load the source patch.'
        if (.not.read_catalog_patch(kind,source_variant,candidate,catalog)) return
        translation=0
        if(present(offset))then
            error='Enter finite lengths for the X, Y and Z placement offsets.'
            if(.not.all(ieee_is_finite(offset)))return
            translation=real(offset,rk)
            if(.not.all(ieee_is_finite(translation)))return
            if(any(translation/=0.0_rk))then
                call translate_patch(candidate%geometry,translation)
            end if
        end if
        new_variant=catalog%patch_count(kind)+1
        candidate%patch_id=new_variant
        candidate%name=patch_name
        error='ForCAD could not sample the new patch.'
        if (.not.can_sample_patch(candidate)) return

        feature=catalog%linked_feature(kind,source_variant)
        if(feature>0)then
            call store_design_branch(catalog%design,[feature],[new_variant],catalog%design%model%feature_count(), &
                catalog%history_path(),blob,error,translation)
            if(len(error)>0)return
            call replay_design_change(catalog%design,blob,.true.,edit,error)
            if(len(error)>0)then
                call release_history_blob(blob)
                return
            end if
        end if
        call record_undo(patch_edit(kind=kind,created_patch_id=new_variant, &
            previous_selection=catalog%selection(kind),operation='patch creation'),catalog,error)
        if(len(error)>0)return
        call advance_patch_revision(candidate)
        call grow_patch_catalog(catalog%catalogs(kind),new_variant)
        call move_patch_entry(candidate,catalog%catalogs(kind)%entries(new_variant))
        catalog%selection(kind)=new_variant
        variant=new_variant
        if(feature>0)call catalog%bind_dimensions(edit,blob)
        error=''
    end procedure catalog_add

    module procedure publish_geometry
        call publish_entries(catalog,[name],kind,variant,error,single=geometry)
    end procedure publish_geometry

    module procedure catalog_publish
        call publish_entries(catalog,names,kind,variant,error,geometries,record,resolutions,operation,replace_ids)
    end procedure catalog_publish

    ! Build each owned patch once. Scalar Core objects and imported batches
    ! share validation, history and atomic publication.
    subroutine publish_entries(catalog,names,kind,variant,error,geometries,record,resolutions,operation,replace_ids,single)
        class(studio_patch_catalog), intent(inout) :: catalog
        character(*), intent(in) :: names(:)
        integer, intent(out) :: kind,variant
        character(:), allocatable, intent(out) :: error
        type(studio_native_patch), optional, intent(in) :: geometries(:)
        logical, optional, intent(in) :: record
        integer, optional, intent(in) :: resolutions(:,:),replace_ids(:)
        character(*), optional, intent(in) :: operation
        class(*), optional, intent(in) :: single
        type(patch_entry), allocatable :: batch(:)
        type(patch_edit) :: edit,stored
        integer,allocatable :: targets(:,:)
        integer :: affected,id
        integer :: i,j,rank,counts(3),selection(3)
        logical :: store_undo

        kind=0; variant=0
        error='No native patches were supplied.'
        if(size(names)==0)return
        if(present(single))then
            if(size(names)/=1)return
        else
            if(.not.present(geometries))return
            if(size(geometries)/=size(names))return
        end if
        if(present(replace_ids))then
            error='Replacement targets must match the supplied patches.'
            if(size(replace_ids)/=size(names).or.any(replace_ids<0))return
            allocate(targets(2,count(replace_ids>0)))
        end if
        affected=0
        if(present(resolutions))then
            error='The display sample counts do not match the imported geometry.'
            if(size(resolutions,1)/=3.or.size(resolutions,2)/=size(names))return
        end if
        counts=[(catalog%patch_count(i),i=1,3)]
        selection=catalog%selection
        edit%batch_counts=counts
        edit%batch_selection=selection
        allocate(batch(size(names)))
        do i=1,size(names)
            error='Missing native geometry for '//trim(names(i))//'.'
            if(present(single))then
                rank=native_patch_kind(single)
            else
                if(.not.allocated(geometries(i)%geometry))return
                rank=native_patch_kind(geometries(i)%geometry)
            end if
            if(rank==0)return
            id=0
            if(present(replace_ids))id=replace_ids(i)
            batch(i)%dimension=rank
            if(id>0)then
                error='Select each existing replacement patch only once.'
                if(id>edit%batch_counts(rank))return
                if(any(targets(1,:affected)==rank.and.targets(2,:affected)==id))return
                affected=affected+1
                targets(:,affected)=[rank,id]
                batch(i)%name=catalog%patch_name(rank,id)
            else
                counts(rank)=counts(rank)+1
                id=counts(rank)
                batch(i)%name=available_patch_name(trim(names(i)),batch(:i-1),catalog)
            end if
            selection(rank)=id
            batch(i)%patch_id=id
            if(present(resolutions))batch(i)%resolution(:rank)=resolutions(:rank,i)
            if(present(single))then
                call copy_native_patch(single,batch(i)%geometry)
            else
                call copy_native_patch(geometries(i)%geometry,batch(i)%geometry)
            end if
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
                call prepare_patch_set_undo(edit,catalog,targets,stored,error)
                if(len(error)==0)call append_patch_undo(catalog,stored)
            else
                call record_undo(edit,catalog,error)
            end if
            if(len(error)>0)then
                kind=0
                variant=0
                return
            end if
        end if
        do rank=1,3
            if(counts(rank)>edit%batch_counts(rank))call grow_patch_catalog(catalog%catalogs(rank),counts(rank))
            do j=1,size(batch)
                if(batch(j)%dimension/=rank)cycle
                call advance_patch_revision(batch(j))
                call move_patch_entry(batch(j),catalog%catalogs(rank)%entries(batch(j)%patch_id))
            end do
        end do
        catalog%selection=selection
        error=''
    end subroutine publish_entries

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
                do index=1,catalog%patch_count(rank)
                    if(name==catalog%patch_name(rank,index))cycle candidate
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

        index=catalog%active_id(kind)
        if(present(patch_id))index=patch_id
        valid=read_catalog_patch(kind,index,patch,catalog)
    end procedure resolve_patch_snapshot

    ! The caller has already checked the rank and variant. A built-in patch
    ! may still be a template until its geometry is first edited.
    logical function has_geometry(catalog,kind,variant) result(stored)
        class(studio_patch_catalog), intent(in) :: catalog
        integer, intent(in) :: kind,variant

        stored=allocated(catalog%catalogs(kind)%entries)
        if(stored)stored=allocated(catalog%catalogs(kind)%entries(variant)%geometry)
    end function

    module procedure read_catalog_patch

        valid=catalog%patch_available(kind,variant)
        if(.not.valid)return
        if(has_geometry(catalog,kind,variant))then
            patch=catalog%catalogs(kind)%entries(variant)
        else
            valid=make_template_patch(kind,variant,patch)
        end if
    end procedure read_catalog_patch

    module procedure store_patch_template

        associate(rank_catalog=>catalog%catalogs(patch%dimension))
            if (.not.allocated(rank_catalog%entries)) allocate(rank_catalog%entries(builtin_samples))
            if (.not.allocated(rank_catalog%entries(patch%patch_id)%geometry)) rank_catalog%entries(patch%patch_id)=patch
        end associate
    end procedure store_patch_template

    ! Detach only knots, controls, weights and wrapping. Native sample caches
    ! and diagnostics must not be copied to the ray preparation thread.
    module procedure catalog_snapshot
        use forcad_studio_core_codec, only: collect_native_patch_data
        type(patch_entry) :: patch

        ok=.false.
        if(.not.catalog%patch_available(kind,variant))return
        if(has_geometry(catalog,kind,variant))then
            ok=collect_native_patch_data(catalog%catalogs(kind)%entries(variant)%geometry,data)
        else if(make_template_patch(kind,variant,patch))then
            ok=collect_native_patch_data(patch%geometry,data)
        end if
    end procedure catalog_snapshot

    module procedure catalog_copy_geometry
        type(patch_entry) :: patch

        if(.not.read_catalog_patch(kind,variant,patch,catalog))return
        call move_alloc(patch%geometry,geometry)
    end procedure catalog_copy_geometry

    ! The returned entry is borrowed only within a read operation. Templates
    ! that have never been materialized live in the caller's local fallback.
    module procedure lookup_patch
        nullify(entry)
        if(.not.catalog%patch_available(kind,variant))return
        if(has_geometry(catalog,kind,variant))then
            entry=>catalog%catalogs(kind)%entries(variant)
        else if(make_template_patch(kind,variant,fallback))then
            entry=>fallback
        end if
    end procedure

    module procedure catalog_analysis
        use forcad_core, only: curve,surface,volume
        type(patch_entry), target :: fallback
        type(patch_entry), pointer :: entry

        call lookup_patch(catalog,kind,variant,fallback,entry)
        if(.not.associated(entry))return
        select type(owner=>entry%geometry)
        type is(curve)
            call owner%analysis(data,shared=.true.)
        type is(surface)
            call owner%analysis(data,shared=.true.)
        type is(volume)
            call owner%analysis(data,shared=.true.)
        end select
    end procedure

    module procedure catalog_sample_field
        use forcad_core, only: curve,surface,volume
        type(patch_entry) :: fallback

        ok=.false.
        if(.not.catalog%patch_available(kind,variant))return
        if(has_geometry(catalog,kind,variant))then
            call sample(catalog%catalogs(kind)%entries(variant)%geometry)
        else if(make_template_patch(kind,variant,fallback))then
            call sample(fallback%geometry)
        end if
    contains
        subroutine sample(geometry)
            class(*), intent(in) :: geometry
            logical :: centers

            centers=data%field_location(id)=='element'
            select type(owner=>geometry)
            type is(curve)
                call owner%sample_field(data,id,samples,values,ok,centers=centers)
            type is(surface)
                call owner%sample_field(data,id,samples,values,ok,centers=centers)
            type is(volume)
                call owner%sample_field(data,id,samples,values,ok,centers=centers)
            end select
        end subroutine
    end procedure

    ! Copy directly to an owned typed result without staging an entire patch entry.
    module procedure catalog_geometry
        use forcad_core, only: curve,surface,volume
        type(patch_entry), target :: fallback
        type(patch_entry), pointer :: entry

        ok=.false.
        call lookup_patch(catalog,kind,variant,fallback,entry)
        if(.not.associated(entry))return
        select type(value)
        type is(curve)
            select type(source=>entry%geometry)
            type is(curve)
                value=source
                ok=.true.
            end select
        type is(surface)
            select type(source=>entry%geometry)
            type is(surface)
                value=source
                ok=.true.
            end select
        type is(volume)
            select type(source=>entry%geometry)
            type is(volume)
                value=source
                ok=.true.
            end select
        end select
    end procedure catalog_geometry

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

end submodule forcad_studio_patch_catalog
