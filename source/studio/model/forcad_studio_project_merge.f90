module forcad_studio_project_merge
    use, intrinsic :: iso_c_binding, only: c_double
    use forcad_core, only: rk, analysis_data, transform_t => transform, frame_t => frame
    use forcad_studio_core_transforms, only: transform_patch
    use fordebug, only: debug
    use forcad_studio_fields, only: field_store
    use forcad_studio_document, only: studio_document_t, record_document_merge, commit_lights
    use forcad_studio_mesh, only: studio_mesh_t
    use forcad_studio_multipatch, only: multipatch_draft
    use forcad_studio_patch_groups, only: multipatch_collection, count_multipatches, restore_multipatch_definitions
    use forcad_studio_scene, only: release_unused_textures, refresh_studio_scene, frame_studio_scene, scene_patch_appearance, &
        restore_patch_appearance, texture_anchor_frame
    use forcad_render, only: texture_mapping_t => texture_mapping
    use forcad_studio_textures, only: texture_exists,texture_count,copy_texture,truncate_textures
    use forcad_studio_lights, only: light_set,light_count,import_lights,move_lights,uses_environment,environment_image, &
        move_panorama,stamp_panorama
    use forcad_studio_materials, only: material_slots,import_materials,valid_links,valid_boundary,scaled_mapping,refresh_data_maps
    use forcad_studio_property_stream, only: appearance_fields
    use forcad_studio_selection, only: selection_target_t, selection_patch, selection_assembly, selection_mesh
    use forcad_studio_patch, only: studio_patch_catalog, studio_native_patch
    use forcad_studio_units, only: display_length
    use forcad_studio_labels, only: integer_text
    implicit none(type, external)
    private

    public :: merge_studio_document,merge_targets,collect_merge_targets,unique_assembly_name

    type :: merge_targets
        logical,allocatable :: patches(:,:),selected_patches(:,:),assemblies(:),selected_assemblies(:),meshes(:)
    end type merge_targets

contains

    logical function merge_studio_document(destination,source,message,selection,added) result(merged)
        type(studio_document_t),intent(inout) :: destination
        type(studio_document_t),intent(in) :: source
        character(:),allocatable,intent(out) :: message
        type(selection_target_t),intent(in),optional :: selection(:)
        type(selection_target_t),allocatable,intent(out),optional :: added(:)
        type(merge_targets) :: targets
        type(field_store) :: imported
        type(light_set) :: lights
        type(environment_image) :: image
        type(multipatch_collection) :: assemblies
        type(studio_mesh_t),allocatable :: meshes(:)
        integer,allocatable :: patch_ids(:,:),assembly_ids(:),texture_ids(:)
        logical,allocatable :: used(:)
        type(frame_t),allocatable :: fixed(:)
        integer :: prior_assemblies,prior_meshes,i,rank
        real(c_double) :: scale
        logical :: was_framed,environment
        integer :: status
        character(:),allocatable :: operation,detail

        merged=.false.
        if(present(added))allocate(added(0))
        call collect_merge_targets(source,selection,targets,message)
        if(len(message)>0)return
        call collect_material_targets(source,targets%patches,used,fixed,message)
        if(len(message)>0)return
        scale=display_length(1.0_c_double,source%model_unit,destination%model_unit)
        ! Import project lighting only for a whole file. Clipboard geometry
        ! must never replace or duplicate the lighting of the destination.
        environment=.not.present(selection).and.uses_environment(source%scene%lights).and. &
            .not.uses_environment(destination%scene%lights)
        if(.not.present(selection).and.(light_count(source%scene%lights)>0.or.environment))then
            lights=destination%scene%lights
            call import_lights(lights,source%scene%lights,source%frames,scale,destination%model_unit,message)
            if(len(message)>0)return
            if(environment)then
                ! Transfer evaluated values. The receiving project may already
                ! have unrelated parameters with exactly the same names.
                lights%environment=source%scene%lights%environment
                lights%environment%expression=''
                if(source%scene%lights%asset/=0)then
                    message='Cannot transfer the project panorama.'
                    if(.not.allocated(source%scene%radiance%pixels))return
                    allocate(image%pixels,source=source%scene%radiance%pixels,stat=status)
                    if(status/=0)return
                    if(destination%scene%radiance%last_id==huge(0))return
                    call stamp_panorama(image,destination%scene%radiance%last_id+1)
                    lights%asset=image%id
                    if(lights%environment%image/=0)lights%environment%image=image%id
                    message=''
                end if
            end if
            if(.not.any(targets%patches))then
                merged=commit_lights(destination,lights,message,image=image)
                return
            end if
        else if(.not.any(targets%patches))then
            message='The destination already has an environment.'
            return
        end if
        operation='Project import'
        if(present(selection))operation='Paste'
        prior_assemblies=count_multipatches(destination%multipatches)
        prior_meshes=destination%mesh_count()
        ! The new patches form one append-only history entry. Roll back just
        ! that suffix on failure, without cloning the destination geometry.
        associate(patches=>destination%patches)
            call stage_patches(patches,source,targets%patches,scale,patch_ids,message,operation)
            if(len(message)>0)return
            call stage_assemblies(assemblies,source,destination%multipatches,targets%assemblies,patch_ids,patches,assembly_ids,message)
            if(len(message)==0)call stage_meshes(meshes,source,destination,targets%meshes,patch_ids,assembly_ids, &
                assemblies,patches,prior_assemblies,scale,message)
            if(len(message)==0)call stage_analysis(imported,source,targets,patch_ids,assembly_ids, &
                prior_assemblies,prior_meshes,message)
            if(len(message)==0.and.source%model_unit==destination%model_unit)then
                call patches%import_dimensions(source%patches,patch_ids,destination%model_unit,message)
            end if
            if(len(message)==0)call stage_images(destination,source,used,texture_ids,scale,message)
            if(len(message)>0)then
                call patches%undo(rank,detail)
                if(len(detail)>0)message=message//' '//detail
                return
            end if
        end associate
        if(size(assemblies%groups)>0)then
            if(prior_assemblies==0)then
                call move_alloc(assemblies%groups,destination%multipatches%groups)
            else
                destination%multipatches%groups=[destination%multipatches%groups,assemblies%groups]
            end if
        end if
        do i=1,size(meshes)
            call destination%append_mesh(meshes(i))
        end do
        if(size(meshes)>0)destination%mesh_generation=destination%mesh_generation+1
        do i=1,imported%count()
            associate(entry=>imported%entries(i))
                call destination%fields%append(entry%target,destination%field_revision(entry%target),entry%data)
            end associate
        end do
        call record_document_merge(destination,prior_assemblies,prior_meshes,operation,environment)
        if(allocated(lights%items))call move_lights(lights,destination%scene%lights)
        if(environment)call move_panorama(image,destination%scene%radiance)
        was_framed=destination%scene%framed
        call refresh_studio_scene(destination%scene,catalog=destination%patches)
        call restore_transferred_appearance(destination,source,patch_ids,used,texture_ids,scale,fixed)
        if(.not.was_framed)call frame_studio_scene(destination%scene)
        if(present(added))call list_added_objects(targets,patch_ids,assembly_ids,prior_assemblies,prior_meshes,added)
        merged=.true.
    end function merge_studio_document

    ! Paste only records whose owner is included. Geometry units can be
    ! converted on import, while solver values keep their explicit labels.
    ! Detach imported samples before committing any changes. The original
    ! project may be moved, deleted or overwritten immediately afterwards.
    subroutine stage_analysis(imported,source,targets,patch_ids,assembly_ids,prior_groups,prior_meshes,message)
        type(field_store), intent(out) :: imported
        character(:), allocatable, intent(out) :: message
        type(debug) :: issue
        type(studio_document_t), intent(in) :: source
        type(merge_targets), intent(in) :: targets
        integer, intent(in) :: patch_ids(:,:),assembly_ids(:),prior_groups,prior_meshes
        type(selection_target_t) :: item
        type(analysis_data) :: copy
        integer :: i,id

        message=''
        do i=1,source%fields%count()
            item=source%fields%entries(i)%target
            if(source%field_index(item)/=i)cycle
            id=item%id
            select case(item%category)
            case(selection_mesh)
                if(.not.targets%meshes(id))cycle
                item%id=prior_meshes+count(targets%meshes(:id))
            case(selection_assembly)
                if(assembly_ids(id)<1)cycle
                item%id=prior_groups+assembly_ids(id)
            case(selection_patch)
                if(.not.targets%patches(id,item%rank))cycle
                item%id=patch_ids(id,item%rank)
            case default
                cycle
            end select
            copy=source%fields%entries(i)%data
            if(copy%is_indexed())then
                call copy%materialize(issue)
                if(issue%has_error())then
                    message='Could not read the recorded results from the source project.'
                    return
                end if
            end if
            call imported%append(item,source%fields%entries(i)%revision,copy)
        end do
    end subroutine

    subroutine collect_merge_targets(source,selection,targets,message)
        type(studio_document_t),intent(in) :: source
        type(selection_target_t),intent(in),optional :: selection(:)
        type(merge_targets),intent(out) :: targets
        character(:),allocatable,intent(out) :: message
        integer :: counts(3),assemblies,meshes,i,rank,id,group

        counts=[(source%patches%patch_count(rank),rank=1,3)]
        assemblies=count_multipatches(source%multipatches)
        meshes=source%mesh_count()
        allocate(targets%patches(maxval(counts),3),source=.false.)
        allocate(targets%selected_patches(maxval(counts),3),source=.false.)
        allocate(targets%assemblies(assemblies),targets%selected_assemblies(assemblies),targets%meshes(meshes),source=.false.)
        if(present(selection))then
            message='A selected object is no longer available to copy.'
            do i=1,size(selection)
                if(.not.selection(i)%is_whole())then
                    message='Select whole patches, multipatches or meshes to copy them.'
                    return
                end if
                id=selection(i)%id
                rank=selection(i)%rank
                select case(selection(i)%category)
                case(selection_patch)
                    if(.not.source%has_patch(rank,id))return
                    targets%selected_patches(id,rank)=.true.
                case(selection_assembly)
                    if(id<1.or.id>assemblies)return
                    targets%selected_assemblies(id)=.true.
                case(selection_mesh)
                    if(id<1.or.id>meshes)return
                    targets%meshes(id)=.true.
                case default
                    return
                end select
            end do
        else
            do rank=1,3
                do id=1,counts(rank)
                    targets%selected_patches(id,rank)=source%has_patch(rank,id)
                end do
            end do
            targets%selected_assemblies=.true.
            do id=1,meshes
                targets%meshes(id)=source%mesh_valid(id)
            end do
        end if
        targets%patches=targets%selected_patches
        targets%assemblies=targets%selected_assemblies
        do id=1,meshes
            if(.not.targets%meshes(id))cycle
            if(.not.source%mesh_valid(id))then
                message='Regenerate the selected mesh before copying it.'
                return
            end if
            group=source%mesh_source(id)
            if(group>0)then
                targets%assemblies(group)=.true.
            else
                rank=source%meshes(id)%kind
                targets%patches(source%meshes(id)%variant,rank)=.true.
            end if
        end do
        message='A referenced assembly member is missing from the source project.'
        do id=1,assemblies
            if(.not.targets%assemblies(id))cycle
            associate(definition=>source%multipatches%groups(id)%definition)
                rank=definition%kind
                if(.not.allocated(definition%members).or.rank<1.or.rank>3)return
                do i=1,size(definition%members)
                    group=definition%members(i)
                    if(.not.source%patches%patch_available(rank,group))return
                    targets%patches(group,rank)=.true.
                end do
            end associate
        end do
        message='There are no objects to transfer.'
        if(any(targets%patches).or.(.not.present(selection).and. &
            (light_count(source%scene%lights)>0.or.uses_environment(source%scene%lights))))message=''
    end subroutine collect_merge_targets

    subroutine stage_patches(patches,source,selected,scale,patch_ids,message,operation)
        type(studio_patch_catalog),intent(inout) :: patches
        type(studio_document_t),intent(in) :: source
        logical,intent(in) :: selected(:,:)
        real(c_double),intent(in) :: scale
        integer,allocatable,intent(out) :: patch_ids(:,:)
        character(:),allocatable,intent(out) :: message
        character(*),intent(in) :: operation
        type(studio_native_patch),allocatable :: geometry(:)
        character(:),allocatable :: names(:)
        type(transform_t) :: transform
        integer,allocatable :: resolutions(:,:)
        integer :: rank,id,index,name_length,n,counts(3),kind,variant

        n=count(selected)
        allocate(geometry(n),resolutions(3,n))
        allocate(patch_ids(size(selected,1),size(selected,2)),source=0)
        name_length=1
        do rank=1,3
            do id=1,size(selected,1)
                if(.not.selected(id,rank))cycle
                name_length=max(name_length,len(source%patches%patch_name(rank,id)))
            end do
        end do
        allocate(character(name_length)::names(n))
        counts=[(patches%patch_count(rank),rank=1,3)]
        transform%linear=scale*transform%linear
        index=0
        do rank=1,3
            do id=1,size(selected,1)
                if(.not.selected(id,rank))cycle
                index=index+1
                names(index)=source%patches%patch_name(rank,id)
                call source%patches%copy_geometry(rank,id,geometry(index)%geometry)
                message='The native geometry for '//trim(names(index))//' could not be copied.'
                if(.not.allocated(geometry(index)%geometry))return
                if(scale/=1.0_c_double)then
                    if(.not.transform_patch(geometry(index)%geometry,transform))return
                end if
                counts(rank)=counts(rank)+1
                patch_ids(id,rank)=counts(rank)
                resolutions(:,index)=source%patches%patch_resolution(rank,id)
            end do
        end do
        call patches%publish(geometry,names,kind,variant,message,resolutions=resolutions,operation=operation)
    end subroutine stage_patches

    subroutine stage_assemblies(assemblies,source,existing,selected,patch_ids,patches,assembly_ids,message)
        type(multipatch_collection),intent(out) :: assemblies
        type(studio_document_t),intent(in) :: source
        type(multipatch_collection),intent(in) :: existing
        logical,intent(in) :: selected(:)
        integer,intent(in) :: patch_ids(:,:)
        type(studio_patch_catalog),intent(in) :: patches
        integer,allocatable,intent(out) :: assembly_ids(:)
        character(:),allocatable,intent(out) :: message
        type(multipatch_draft),allocatable :: definitions(:)
        integer :: id,n,rank,i,first,second

        allocate(assembly_ids(size(selected)),source=0)
        allocate(definitions(count(selected)))
        message='A source assembly join references missing geometry.'
        n=0
        do id=1,size(selected)
            if(.not.selected(id))cycle
            n=n+1
            assembly_ids(id)=n
            definitions(n)=source%multipatches%groups(id)%definition
            associate(definition=>definitions(n))
                rank=definition%kind
                definition%name=unique_assembly_name(definition%name,existing,definitions(:n-1))
                if(allocated(definition%joins))then
                    do i=1,size(definition%joins)
                        first=definition%joins(i)%patch_a
                        second=definition%joins(i)%patch_b
                        if(.not.any(definition%members==first).or..not.any(definition%members==second))return
                        definition%joins(i)%patch_a=patch_ids(first,rank)
                        definition%joins(i)%patch_b=patch_ids(second,rank)
                    end do
                end if
                definition%members=patch_ids(definition%members,rank)
            end associate
        end do
        call restore_multipatch_definitions(assemblies,definitions,catalog=patches)
        message=''
    end subroutine stage_assemblies

    function unique_assembly_name(base,existing,staged) result(name)
        character(*),intent(in) :: base
        type(multipatch_collection),intent(in) :: existing
        type(multipatch_draft),intent(in) :: staged(:)
        character(:),allocatable :: name
        integer :: serial,i

        name=base
        serial=2
        do
            if(.not.any([(name==existing%groups(i)%definition%name,i=1,count_multipatches(existing))]).and. &
                .not.any([(name==staged(i)%name,i=1,size(staged))]))return
            name=base//' ('//integer_text(serial)//')'
            serial=serial+1
        end do
    end function unique_assembly_name

    subroutine stage_meshes(meshes,source,destination,selected,patch_ids,assembly_ids,assemblies,patches,prior_assemblies,scale,message)
        type(studio_mesh_t),allocatable,intent(out) :: meshes(:)
        type(studio_document_t),intent(in) :: source,destination
        logical,intent(in) :: selected(:)
        integer,intent(in) :: patch_ids(:,:),assembly_ids(:),prior_assemblies
        type(multipatch_collection),intent(in) :: assemblies
        type(studio_patch_catalog),intent(in) :: patches
        real(c_double),intent(in) :: scale
        character(:),allocatable,intent(out) :: message
        integer,allocatable :: members(:)
        integer :: id,n,kind,group,i
        real(rk) :: mesh_scale

        allocate(meshes(count(selected)))
        mesh_scale=real(scale,rk)
        message=''
        n=0
        do id=1,size(selected)
            if(.not.selected(id))cycle
            n=n+1
            associate(original=>source%meshes(id),mesh=>meshes(n))
                kind=original%kind
                mesh=studio_mesh_t(kind=kind,samples=original%samples,nodes=original%nodes,elements=original%elements, &
                    target_size=original%target_size*mesh_scale,visible=original%visible, &
                    per_patch_sizing=original%per_patch_sizing,synchronize=original%synchronize,parts=original%parts)
                if(allocated(original%requested))mesh%requested=original%requested
                group=source%mesh_source(id)
                if(group>0)then
                    group=assembly_ids(group)
                    associate(assembly=>assemblies%groups(group))
                        if(.not.assembly%validation%valid)then
                            message='The copied assembly could not be validated for its mesh.'
                            return
                        end if
                        mesh%group=prior_assemblies+group
                        mesh%source_group=assembly%definition%name
                        members=assembly%definition%members
                    end associate
                else
                    mesh%variant=patch_ids(original%variant,kind)
                    members=[mesh%variant]
                end if
                mesh%name=unique_mesh_name(original%name,destination,meshes(:n-1))
                do i=1,size(mesh%parts)
                    mesh%parts(i)%variant=members(i)
                    mesh%parts(i)%revision=patches%patch_revision(kind,members(i),mesh=.true.)
                    if(mesh_scale/=1.0_rk)mesh%parts(i)%points=mesh_scale*mesh%parts(i)%points
                end do
                if(allocated(original%connected_points))then
                    mesh%connected_points=original%connected_points
                    mesh%connected_cells=original%connected_cells
                    if(mesh_scale/=1.0_rk)mesh%connected_points=mesh_scale*mesh%connected_points
                end if
            end associate
        end do
    end subroutine stage_meshes

    function unique_mesh_name(base,destination,staged) result(name)
        character(*),intent(in) :: base
        type(studio_document_t),intent(in) :: destination
        type(studio_mesh_t),intent(in) :: staged(:)
        character(:),allocatable :: name
        integer :: serial,i

        name=base
        serial=2
        do
            if(.not.any([(name==destination%meshes(i)%name,i=1,destination%mesh_count())]).and. &
                .not.any([(name==staged(i)%name,i=1,size(staged))]))return
            name=base//' ('//integer_text(serial)//')'
            serial=serial+1
        end do
    end function unique_mesh_name

    subroutine collect_material_targets(source,selected,used,fixed,message)
        type(studio_document_t),intent(in) :: source
        logical,intent(in) :: selected(:,:)
        logical,allocatable,intent(out) :: used(:)
        type(frame_t),allocatable,intent(out) :: fixed(:)
        character(:),allocatable,intent(out) :: message
        integer :: kind,id,i,fields(appearance_fields)
        logical :: valid

        message=''
        allocate(used(material_slots(source%scene%library)),source=.false.)
        if(size(used)==0)return
        do kind=1,3
            do id=1,size(selected,1)
                if(.not.selected(id,kind))cycle
                fields=scene_patch_appearance(source%scene,kind,id)
                if(.not.valid_links(source%scene%library,fields))then
                    message='A selected material is no longer available to copy.'
                    return
                end if
                if(.not.valid_boundary(source%scene%library,kind,fields))then
                    message='Closed transmission requires a whole volume without partial face overrides.'
                    return
                end if
                do i=8,appearance_fields
                    if(fields(i)>0)used(fields(i))=.true.
                end do
            end do
        end do
        ! A partial copy cannot keep a reference to a foreign patch. Capture
        ! its current placement before touching the destination.
        do i=1,size(used)
            if(.not.used(i))cycle
            associate(a=>source%scene%library%items(i)%anchor)
                if(a(1)==0)cycle
                if(selected(a(2),a(1)))cycle
                if(.not.allocated(fixed))allocate(fixed(size(used)))
                call texture_anchor_frame(source%scene,source%patches,a,fixed(i),valid)
                if(valid)cycle
                message='Choose a valid texture anchor before copying this material.'
                return
            end associate
        end do
    end subroutine collect_material_targets

    subroutine stage_images(destination,source,used,ids,scale,message)
        type(studio_document_t),intent(inout) :: destination
        type(studio_document_t),intent(in) :: source
        logical,intent(in) :: used(:)
        integer,allocatable,intent(out) :: ids(:)
        real(c_double),intent(in) :: scale
        character(:),allocatable,intent(out) :: message
        integer :: i,id,n
        type(texture_mapping_t) :: mapping

        allocate(ids(texture_count(source%scene%textures)),source=0)
        n=texture_count(destination%scene%textures)
        message=''
        do i=1,size(used)
            if(.not.used(i))cycle
            if(source%scene%library%items(i)%detail%absorption_distance*scale>1.0e12_c_double)then
                message='The absorption distance exceeds 1e12 in the destination model units.'
                exit
            end if
            id=source%scene%library%items(i)%texture
            if(id==0)cycle
            mapping=scaled_mapping(source%scene%library%items(i)%mapping,scale)
            if(.not.texture_exists(source%scene%textures,id).or..not.mapping%is_valid())then
                message='A selected texture or its mapping cannot be transferred.'
                exit
            end if
            if(ids(id)/=0)cycle
            call copy_texture(destination%scene%textures,source%scene%textures%items(id),ids(id),message)
            if(len(message)>0)exit
        end do
        if(len(message)>0)then
            call truncate_textures(destination%scene%textures,n)
            call release_unused_textures(destination%scene)
        end if
    end subroutine stage_images

    subroutine restore_transferred_appearance(destination,source,patch_ids,used,texture_ids,scale,fixed)
        type(studio_document_t),intent(inout) :: destination
        type(studio_document_t),intent(in) :: source
        integer,intent(in) :: patch_ids(:,:)
        logical,intent(in) :: used(:)
        integer,intent(in) :: texture_ids(:)
        type(frame_t),allocatable,intent(in) :: fixed(:)
        real(c_double),intent(in) :: scale
        integer,allocatable :: ids(:)
        integer :: rank,id,variant,fields(appearance_fields),i

        ! Remap each material once, including definitions shared by several faces.
        if(any(used))then
            call import_materials(destination%scene%library,source%scene%library,used,ids,texture_ids,scale)
            call refresh_data_maps(destination%scene%library,destination%scene%textures)
        end if
        do i=1,size(used)
            if(.not.used(i))cycle
            associate(item=>destination%scene%library%items(ids(i)))
                if(item%anchor(1)==0)cycle
                variant=patch_ids(item%anchor(2),item%anchor(1))
                if(variant>0)then
                    item%anchor(2)=variant
                else
                    item%anchor=0
                    item%mapping%patch_local=.false.
                    item%mapping%origin=scale*fixed(i)%origin
                    item%mapping%x=fixed(i)%axes(:,1)
                    item%mapping%y=fixed(i)%axes(:,2)
                end if
            end associate
        end do

        do rank=1,3
            if(.not.allocated(source%scene%catalog(rank)%entries))cycle
            do id=1,min(size(patch_ids,1),size(source%scene%catalog(rank)%entries))
                variant=patch_ids(id,rank)
                if(variant==0)cycle
                fields=scene_patch_appearance(source%scene,rank,id)
                if(allocated(ids))then
                    do i=8,appearance_fields
                        if(fields(i)>0)fields(i)=ids(fields(i))
                    end do
                end if
                call restore_patch_appearance(destination%scene,rank,variant,fields)
            end do
        end do
    end subroutine restore_transferred_appearance

    subroutine list_added_objects(targets,patch_ids,assembly_ids,prior_assemblies,prior_meshes,added)
        type(merge_targets),intent(in) :: targets
        integer,intent(in) :: patch_ids(:,:),assembly_ids(:),prior_assemblies,prior_meshes
        type(selection_target_t),allocatable,intent(out) :: added(:)
        integer :: id,rank,n,mesh

        allocate(added(count(targets%selected_patches)+count(targets%selected_assemblies)+count(targets%meshes)))
        n=0
        do id=1,size(assembly_ids)
            if(.not.targets%selected_assemblies(id))cycle
            n=n+1
            added(n)=selection_target_t(selection_assembly,prior_assemblies+assembly_ids(id))
        end do
        mesh=prior_meshes
        do id=1,size(targets%meshes)
            if(.not.targets%meshes(id))cycle
            n=n+1
            mesh=mesh+1
            added(n)=selection_target_t(selection_mesh,mesh)
        end do
        do rank=1,3
            do id=1,size(patch_ids,1)
                if(.not.targets%selected_patches(id,rank))cycle
                n=n+1
                added(n)=selection_target_t(selection_patch,patch_ids(id,rank),rank)
            end do
        end do
    end subroutine list_added_objects
end module forcad_studio_project_merge
