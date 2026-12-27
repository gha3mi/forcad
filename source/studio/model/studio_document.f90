module studio_document
    use, intrinsic :: iso_fortran_env, only: int64,iostat_end
    use forcad_raster, only: raster_light
    use studio_single_patch, only: studio_patch_catalog,next_patch_revision,single_patch_mesh_revision,usable_undo_stamp, &
        single_patch_undo_stamp,undo_single_patch,redo_single_patch,studio_patch_replay,release_patch_replay,clear_patch_history, &
        remove_single_patches,move_studio_patch_catalog
    use studio_single_patch, only: studio_native_patch,publish_native_patches,active_patch_id,set_active_patch, &
        studio_patch_resolution,patch_history_project
    use studio_dimensions, only: dimension_edit,apply_design_change,read_design_geometry,store_design_change,frame_key
    use studio_textures, only: prepare_textures
    use studio_scene, only: studio_scene_t,release_unused_textures,project_patch_exists,project_geometry_targets,scene_patch_appearance, &
        studio_material_replay,record_appearance,clear_material_history,snapshot_scene_properties,restore_scene_properties,move_studio_scene
    use studio_multipatch_collection, only: multipatch_collection,multipatch_undo_stamp,count_multipatches,multipatch_contains, &
        multipatch_replay,release_multipatch_replay,clear_multipatch_history,append_multipatch_definitions,truncate_multipatches, &
        erase_multipatch_definitions,insert_multipatch_definitions,move_multipatch_collection
    use studio_multipatch, only: multipatch_draft
    use studio_multipatch_stream, only: save_group_history,load_group_history
    use studio_coordinate_frames, only: frame_collection
    use studio_property_stream, only: studio_property_values,save_property_history,load_property_history,appearance_fields
    use studio_lights, only: light_definition,light_set,light_slots,same_lights,driven_lights,resolve_lights, &
        environment_definition,environment_image,move_lights,stamp_panorama,move_panorama
    use forcad_rgbe, only: read_rgbe
    use studio_system_memory, only: operation_memory_budget,memory_limit_message
    use studio_materials, only: material_library,same_library,material_slots,same_light,refresh_data_maps, &
        distance_channel,first_mapping,resolve_materials
    use studio_mesh, only: studio_mesh_t, move_studio_mesh,mesh_rule_current
    use studio_project_mesh, only: write_session_mesh,read_session_mesh
    use studio_history_storage, only: empty_history_blob,history_blob,create_history_blob,open_history_blob,release_history_blob
    use studio_units, only: unitless,valid_unit_id
    use studio_platform_files, only: last_path_separator
    implicit none(type, external)
    private

    ! Optional listener for synchronous regeneration. The document owns no UI
    ! state and never dispatches events while an edit is being validated.
    type,abstract,public :: regeneration_listener
    contains
        procedure(report_regeneration),deferred :: report
    end type

    abstract interface
        subroutine report_regeneration(self,completed,total)
            import regeneration_listener
            implicit none(type,external)
            class(regeneration_listener),intent(inout) :: self
            integer,intent(in) :: completed,total
        end subroutine
    end interface

    type, public :: studio_mesh_edit
        integer(int64) :: stamp=0_int64
        integer :: selection=0
        integer, allocatable :: prior_ids(:),published_ids(:)
        type(history_blob) :: payload=empty_history_blob
    end type studio_mesh_edit

    type, public :: studio_mesh_restore
        type(studio_mesh_t), allocatable, private :: meshes(:)
        integer, allocatable, private :: source_ids(:),target_ids(:)
    end type studio_mesh_restore

    type :: studio_merge_edit
        integer(int64) :: stamp=0_int64, patch_stamp=0_int64
        integer :: assemblies=0,meshes=0,materials=0,lights=0
        logical :: environment=.false.
        character(:),allocatable :: operation
    end type studio_merge_edit

    type :: studio_properties_edit
        integer(int64) :: stamp=0
        type(history_blob) :: payload=empty_history_blob
        character(:), allocatable :: operation
    end type studio_properties_edit

    type :: studio_merge_replay
        type(studio_merge_edit) :: edit
        type(studio_patch_replay) :: patches
        type(studio_mesh_edit) :: meshes
        type(history_blob) :: groups=empty_history_blob,materials=empty_history_blob
    end type studio_merge_replay

    type :: studio_deletion_edit
        integer(int64) :: stamp=0_int64,patch_stamp=0_int64
        integer, allocatable :: groups(:)
        type(history_blob) :: definitions=empty_history_blob
        type(studio_mesh_edit) :: meshes=studio_mesh_edit()
    end type studio_deletion_edit

    type :: studio_deletion_replay
        type(studio_deletion_edit) :: edit
        type(studio_patch_replay) :: patches
    end type studio_deletion_replay

    type :: saved_patch_state
        integer :: kind,id,appearance(appearance_fields)
        integer(int64) :: revision
        character(:), allocatable :: name
    end type saved_patch_state

    type :: saved_project_state
        type(frame_collection) :: frames
        type(material_library) :: library
        type(raster_light) :: light
        type(light_set) :: lights
        type(saved_patch_state), allocatable :: patches(:)
        integer(int64), allocatable :: mesh_revisions(:)
        logical, allocatable :: mesh_visibility(:)
        integer(int64) :: multipatch_stamp,deletion_stamp,design_stamp=0
        integer :: units(2)
    end type saved_project_state

    type, public :: studio_redo_entry_t
        type(studio_patch_replay) :: patches
        type(studio_mesh_edit) :: meshes
        type(multipatch_replay) :: assembly
        type(studio_material_replay) :: material
        type(studio_merge_replay) :: merge
        type(studio_deletion_replay) :: deletion
        type(studio_properties_edit) :: properties
        type(history_blob) :: appearance=empty_history_blob
        type(studio_redo_entry_t), allocatable :: next
        integer(int64) :: undo_stamp=0
        integer :: source=0
        logical :: parameter_only=.false.
    end type studio_redo_entry_t

    type, public :: studio_document_t
        type(frame_collection) :: frames
        type(studio_patch_catalog) :: patches
        type(studio_scene_t) :: scene
        type(multipatch_collection) :: multipatches
        type(studio_mesh_t), allocatable :: meshes(:)
        type(studio_mesh_edit), allocatable, private :: mesh_history(:)
        integer, private :: mesh_undo_count=0
        type(studio_merge_edit), allocatable, private :: merge_history(:)
        type(studio_deletion_edit), allocatable, private :: deletion_history(:)
        type(studio_properties_edit), allocatable, private :: properties_history(:)
        integer(int64) :: mesh_generation=0
        type(studio_redo_entry_t), allocatable, private :: redo
        character(:), allocatable :: project_path,project_directory,sample_title
        type(saved_project_state), allocatable, private :: saved_project
        integer(int64) :: document_revision=0
        integer :: model_unit=unitless,display_unit=unitless
        logical :: document_started=.false.,show_templates=.true.
    end type studio_document_t

    public :: reset_document_session, mark_document_saved, document_has_changes, document_display_name, move_studio_document
    public :: set_document_project_directory

    public :: texture_placement_warning
    public :: document_has_patch, document_patch_in_assembly, document_mesh_count, document_mesh_source_group
    public :: append_document_mesh, record_document_mesh_edit, remove_document_mesh, document_mesh_valid
    public :: document_mesh_undo_stamp,undo_document_mesh_edit,redo_document_mesh_edit,remove_construction_mesh
    public :: capture_document_mesh_edit,stage_document_mesh_edit,apply_document_mesh_edit
    public :: record_mesh_updates,stage_linked_mesh_history,apply_linked_mesh_history
    public :: swap_document_mesh_edit,release_document_mesh_edit,clear_document_mesh_history
    public :: remember_document_redo,take_document_redo,release_document_redo,clear_document_history
    public :: discard_stale_redo,can_restore_document_redo
    public :: record_document_merge,document_merge_undo_stamp,undo_document_merge,redo_document_merge
    public :: activate_working_frame,commit_working_frames,publish_changes
    public :: edit_light_source,edit_environment,commit_lights,change_document_units
    public :: record_document_properties,document_properties_undo_stamp,undo_document_properties,redo_document_properties
    public :: stage_document_mesh_removal
    public :: commit_document_deletion,document_deletion_undo_stamp,undo_document_deletion,redo_document_deletion

contains

    ! Inspect stored Core join diagnostics only at edit/inspection time. No
    ! assumptions about member order, edge direction or matching UV axes.
    function texture_placement_warning(document,slot,anchor_valid) result(warning)
        use forcad, only: coordinate_frame
        use forcad_raster, only: projection_uv,projection_uvw,projection_box,projection_triplanar
        use studio_scene, only: texture_anchor_frame,effective_material_id
        type(studio_document_t),intent(in) :: document
        integer,intent(in) :: slot
        logical,optional,intent(out) :: anchor_valid
        character(:),allocatable :: warning
        type(coordinate_frame) :: placement
        logical :: valid,independent,normal_based
        integer :: i,j

        warning=''
        if(present(anchor_valid))anchor_valid=.false.
        if(slot<1.or.slot>material_slots(document%scene%library))return
        associate(item=>document%scene%library%items(slot))
            if(item%texture<=0)return
            if(item%anchor(1)>0)then
                call texture_anchor_frame(document%scene,document%patches,item%anchor,placement,valid)
                if(present(anchor_valid))anchor_valid=valid
                if(.not.valid)then
                    warning='Texture anchor missing or degenerate. Showing the base finish. Choose a new texture frame.'
                    return
                end if
            end if
            independent=(item%mapping%patch_local.and.item%anchor(1)==0).or. &
                any(item%mapping%projection==[projection_uv,projection_uvw])
            normal_based=any(item%mapping%projection==[projection_box,projection_triplanar])
        end associate
        do i=1,count_multipatches(document%multipatches)
            associate(group=>document%multipatches%groups(i))
                if(.not.allocated(group%definition%joins))cycle
                if(group%validation%valid.and..not.(independent.or.normal_based))cycle
                do j=1,size(group%definition%joins)
                    associate(join=>group%definition%joins(j),kind=>group%definition%kind)
                        if(effective_material_id(document%scene,kind,join%patch_a)/=slot)cycle
                        if(effective_material_id(document%scene,kind,join%patch_b)/=slot)cycle
                        if(.not.group%validation%valid)then
                            warning='Unverified texture seam. Check the multipatch interfaces.'
                            return
                        end if
                        if(independent)then
                            warning='Separate patch coordinates can leave seams. Choose a shared spatial frame.'
                            return
                        end if
                        if(normal_based.and.join%continuity==0)then
                            warning='Box or triplanar textures can change at a crease. Use planar mapping for a common projection.'
                        end if
                    end associate
                end do
            end associate
        end do
    end function

    logical function document_has_patch(document,kind,variant) result(available)
        type(studio_document_t),intent(in)::document
        integer,intent(in)::kind,variant

        available=project_patch_exists(document%show_templates,kind,variant,patches=document%patches)
    end function document_has_patch

    logical function document_patch_in_assembly(document,kind,variant) result(member)
        type(studio_document_t), intent(in) :: document
        integer, intent(in) :: kind,variant
        integer :: id

        member=.true.
        do id=1,count_multipatches(document%multipatches)
            if(multipatch_contains(document%multipatches,id,kind,variant))return
        end do
        member=.false.
    end function document_patch_in_assembly

    subroutine set_document_project_directory(document,folder)
        type(studio_document_t), intent(inout) :: document
        character(*), intent(in), optional :: folder
        character(:), allocatable :: assigned

        if(present(folder))then
            if(len_trim(folder)>0)assigned=folder
        end if
        call move_alloc(assigned,document%project_directory)
        call document%patches%set_history_project(document%project_directory)
    end subroutine set_document_project_directory

    subroutine reset_document_session(document)
        type(studio_document_t), intent(inout) :: document

        document%document_revision=document%document_revision+1
        call clear_document_history(document)
        if(allocated(document%meshes))deallocate(document%meshes)
        if(allocated(document%sample_title))deallocate(document%sample_title)
        if(allocated(document%saved_project))deallocate(document%saved_project)
    end subroutine reset_document_session

    subroutine move_studio_document(source,destination)
        type(studio_document_t),intent(inout) :: source
        type(studio_document_t),intent(out) :: destination

        call move_studio_patch_catalog(source%patches,destination%patches)
        call move_studio_scene(source%scene,destination%scene)
        call move_multipatch_collection(source%multipatches,destination%multipatches)
        destination%frames%active=source%frames%active
        call move_alloc(source%frames%entries,destination%frames%entries)
        source%frames%active=0
        call move_alloc(source%meshes,destination%meshes)
        call move_alloc(source%mesh_history,destination%mesh_history)
        call move_alloc(source%merge_history,destination%merge_history)
        call move_alloc(source%deletion_history,destination%deletion_history)
        call move_alloc(source%properties_history,destination%properties_history)
        destination%mesh_undo_count=source%mesh_undo_count
        destination%mesh_generation=source%mesh_generation
        source%mesh_undo_count=0
        source%mesh_generation=0
        call move_alloc(source%redo,destination%redo)
        call move_alloc(source%sample_title,destination%sample_title)
        call move_alloc(source%project_path,destination%project_path)
        call move_alloc(source%project_directory,destination%project_directory)
        call move_alloc(source%saved_project,destination%saved_project)
        destination%document_revision=source%document_revision
        destination%model_unit=source%model_unit
        destination%display_unit=source%display_unit
        destination%document_started=source%document_started
        destination%show_templates=source%show_templates
        source%model_unit=unitless
        source%display_unit=unitless
        source%document_started=.false.
        source%show_templates=.true.
    end subroutine move_studio_document

    subroutine remember_document_redo(document,entry,undo_stamp)
        type(studio_document_t), intent(inout) :: document
        type(studio_redo_entry_t), allocatable, intent(inout) :: entry
        integer(int64), intent(in) :: undo_stamp

        call move_alloc(document%redo,entry%next)
        entry%undo_stamp=undo_stamp
        call move_alloc(entry,document%redo)
    end subroutine remember_document_redo

    subroutine take_document_redo(document,entry)
        type(studio_document_t), intent(inout) :: document
        type(studio_redo_entry_t), allocatable, intent(out) :: entry

        call move_alloc(document%redo,entry)
        if(allocated(entry))call move_alloc(entry%next,document%redo)
    end subroutine take_document_redo

    logical function can_restore_document_redo(document,undo_stamp) result(available)
        type(studio_document_t), intent(in) :: document
        integer(int64), intent(in) :: undo_stamp

        available=.false.
        if(allocated(document%redo))available=undo_stamp==document%redo%undo_stamp
    end function can_restore_document_redo

    subroutine discard_stale_redo(document,undo_stamp)
        type(studio_document_t), intent(inout) :: document
        integer(int64), intent(in) :: undo_stamp

        if(.not.can_restore_document_redo(document,undo_stamp))call clear_document_redo(document)
    end subroutine discard_stale_redo

    subroutine clear_document_redo(document)
        type(studio_document_t), intent(inout) :: document
        type(studio_redo_entry_t), allocatable :: entry

        do while(allocated(document%redo))
            call take_document_redo(document,entry)
            call release_document_redo(entry)
        end do
    end subroutine clear_document_redo

    subroutine release_document_redo(entry)
        type(studio_redo_entry_t), allocatable, intent(inout) :: entry

        if(.not.allocated(entry))return
        call release_patch_replay(entry%patches)
        call release_document_mesh_edit(entry%meshes)
        call release_multipatch_replay(entry%assembly)
        call release_history_blob(entry%material%payload)
        call release_patch_replay(entry%merge%patches)
        call release_document_mesh_edit(entry%merge%meshes)
        call release_history_blob(entry%merge%groups)
        call release_history_blob(entry%merge%materials)
        call release_patch_replay(entry%deletion%patches)
        call release_deletion_edit(entry%deletion%edit)
        call release_history_blob(entry%properties%payload)
        call release_history_blob(entry%appearance)
        deallocate(entry)
    end subroutine release_document_redo

    subroutine clear_document_history(document)
        type(studio_document_t), intent(inout) :: document
        integer :: i

        call clear_document_redo(document)
        call clear_patch_history(document%patches)
        call clear_material_history(document%scene)
        call clear_multipatch_history(document%multipatches)
        call clear_document_mesh_history(document)
        if(allocated(document%merge_history))deallocate(document%merge_history)
        if(allocated(document%deletion_history))then
            do i=1,size(document%deletion_history)
                call release_deletion_edit(document%deletion_history(i))
            end do
            deallocate(document%deletion_history)
        end if
        if(.not.allocated(document%properties_history))return
        do i=1,size(document%properties_history)
            call release_history_blob(document%properties_history(i)%payload)
        end do
        deallocate(document%properties_history)
    end subroutine clear_document_history

    subroutine publish_changes(document,edit,error,listener)
        class(regeneration_listener),optional,intent(inout) :: listener
        type(studio_document_t),intent(inout) :: document
        type(dimension_edit),intent(in) :: edit
        character(:),allocatable,intent(out) :: error
        type(history_blob) :: blob
        type(studio_native_patch),allocatable :: objects(:)
        integer :: i,j,n,kind,id,selection(3)
        integer,allocatable :: targets(:),resolutions(:,:)
        character(1),allocatable :: names(:)

        n=size(edit%outputs)
        allocate(objects(n),targets(n),resolutions(3,n),names(n))
        names=''
        associate(c=>document%patches)
            selection=[(active_patch_id(i,c),i=1,3)]
            do i=1,n
                if(present(listener))call listener%report(i-1,n)
                j=edit%outputs(i)
                associate(link=>c%design%links(j))
                    kind=link%kind
                    id=link%variant
                end associate
                error='A linked patch was edited independently or removed. Undo that change first.'
                if(c%linked_feature(kind,id)/=j)return
                error='This dimension affects an assembly. Edit independent patches before joining them.'
                if(document_patch_in_assembly(document,kind,id))return
                targets(i)=id
                resolutions(:,i)=studio_patch_resolution(kind,id,c)
                call read_design_geometry(c%design,j,kind,objects(i),error)
                if(len(error)>0)return
            end do
            if(present(listener))call listener%report(0,0)
            call store_design_change(edit,patch_history_project(c),blob,error)
            if(len(error)>0)return
            if(n==0)then
                call c%record_dimensions(edit,blob,error)
                return
            end if
            call publish_native_patches(objects,names,kind,id,error,resolutions=resolutions,operation='dimension', &
                catalog=c,replace_ids=targets)
            if(len(error)>0)then
                call release_history_blob(blob)
                return
            end if
            call c%bind_dimensions(edit,blob)
            do i=1,3
                if(selection(i)>0)call set_active_patch(i,selection(i),c)
            end do
        end associate
    end subroutine

    logical function commit_working_frames(document,frames,operation,reason) result(ok)
        type(studio_document_t),intent(inout) :: document
        type(frame_collection),intent(in) :: frames
        character(*),intent(in) :: operation
        character(:),allocatable,optional,intent(out) :: reason
        type(dimension_edit) :: edit
        integer,allocatable :: nodes(:)
        character(:),allocatable :: error,detail
        integer :: i
        ok=.true.
        if(present(reason))reason=''
        if(document%frames%equivalent(frames))return
        ok=.false.
        if(present(reason))reason='Edit one working frame at a time.'
        if(frames%count()<document%frames%count())return
        do i=1,document%frames%count()
            if(frames%name_at(i)/=document%frames%name_at(i))return
            if(document%frames%matches_placement(frames,i))cycle
            if(edit%frame_index/=0)return
            if(frames%count()/=document%frames%count().or.frames%active/=document%frames%active)return
            edit%frame_index=i
        end do
        if(allocated(document%patches%design).and.edit%frame_index>0)then
            associate(d=>document%patches%design)
                i=edit%frame_index
                if(d%model%id(frame_key(i))>0)then
                    if(present(reason))reason='Restore the original model units before moving this linked frame.'
                    if(d%unit/=document%model_unit)return
                    edit%move_frame=.true.
                    edit%base=frames%placement_at(i)
                    edit%old_frame=document%frames%placement_at(i)
                    call apply_design_change(d,edit,.true.,error,nodes)
                    if(len(error)==0)then
                        edit%outputs=pack(nodes,d%links(nodes)%kind>0.and.d%links(nodes)%variant>0)
                        call publish_changes(document,edit,error)
                        if(len(error)>0)call apply_design_change(d,edit,.false.,detail)
                    end if
                    ok=len(error)==0
                    if(ok)document%frames=frames
                    if(present(reason))reason=error
                    return
                end if
            end associate
        end if
        ok=record_document_properties(document,operation,frames=.true.)
        if(ok)document%frames=frames
        if(present(reason))then
            reason=''
            if(.not.ok)reason='Could not save frame Undo history.'
        end if
    end function commit_working_frames

    logical function activate_working_frame(document,index) result(ok)
        type(studio_document_t),intent(inout) :: document
        integer,intent(in) :: index
        ok=index>=0.and.index<=document%frames%count()
        if(.not.ok.or.index==document%frames%active)return
        ok=record_document_properties(document,'Set working frame',frames=.true.)
        if(ok)document%frames%active=index
    end function activate_working_frame

    ! The UI and Assistant validate exactly the same staged definition.
    ! Deleting a slot never changes a surviving light's identity.
    logical function edit_light_source(document,id,item,remove,error,validate_only) result(changed)
        type(studio_document_t),intent(inout) :: document
        integer,intent(in) :: id
        type(light_definition),intent(in) :: item
        logical,intent(in) :: remove
        character(:),allocatable,intent(out) :: error
        logical,optional,intent(in) :: validate_only
        type(light_set) :: pending
        integer :: n

        changed=.false.
        n=light_slots(document%scene%lights)
        error='Choose an existing project light.'
        if(id<0.or.id>n.or.(id==0.and.remove))return
        if(id>0)then
            if(document%scene%lights%items(id)%name=='')return
        end if
        error='Enter a name for the light.'
        if(.not.remove.and.item%name=='')return
        if(id==0)then
            pending%environment=document%scene%lights%environment
            pending%asset=document%scene%lights%asset
            allocate(pending%items(n+1))
            if(n>0)pending%items(:n)=document%scene%lights%items
            pending%items(n+1)=item
        else
            pending=document%scene%lights
            if(remove)then
                pending%items(id)=light_definition()
            else
                pending%items(id)=item
            end if
        end if
        changed=commit_lights(document,pending,error,validate_only)
    end function

    ! Only a local user import supplies a path. Automation selects the
    ! project image by ID, never by file name. Keep the prior sky on error.
    logical function edit_environment(document,item,error,validate_only,path,remove_image) result(changed)
        type(studio_document_t),intent(inout) :: document
        type(environment_definition),intent(in) :: item
        character(:),allocatable,intent(out) :: error
        logical,optional,intent(in) :: validate_only,remove_image
        character(*),optional,intent(in) :: path
        type(light_set) :: pending
        type(environment_image) :: image
        integer(int64) :: budget,needed
        logical :: remove

        changed=.false.
        remove=.false.
        if(present(remove_image))remove=remove_image
        pending=document%scene%lights
        pending%environment=item
        if(present(path))then
            error='Choose either Import or Remove for the panorama.'
            if(remove)return
            budget=operation_memory_budget()
            call read_rgbe(path,image%pixels,error,budget,needed)
            if(needed>budget)error=memory_limit_message('HDR image',needed,budget)
            if(len(error)>0)return
            error='No project image ID is available.'
            if(document%scene%radiance%last_id==huge(0))return
            call stamp_panorama(image,document%scene%radiance%last_id+1)
            pending%asset=image%id
            pending%environment%image=image%id
        else if(remove)then
            pending%asset=0
            pending%environment%image=0
        end if
        changed=commit_lights(document,pending,error,validate_only,image)
    end function

    logical function commit_lights(document,pending,error,validate_only,image) result(changed)
        type(studio_document_t),intent(inout) :: document
        type(light_set),intent(inout) :: pending
        character(:),allocatable,intent(out) :: error
        logical,optional,intent(in) :: validate_only
        type(environment_image),optional,intent(inout) :: image
        type(studio_property_values) :: before
        logical :: replace

        changed=.false.
        call resolve_lights(pending,document%patches%design,document%model_unit,document%frames,error)
        if(len(error)>0)return
        changed=.not.same_lights(document%scene%lights,pending)
        if(.not.changed)return
        if(present(validate_only))then
            if(validate_only)return
        end if
        before%lights=document%scene%lights
        replace=pending%asset/=document%scene%radiance%id
        if(replace)then
            changed=.false.
            error='An environment image is missing.'
            if(.not.present(image))return
            if(image%id/=pending%asset)return
            error=''
        end if
        changed=record_appearance(document%scene,document%patches,before,replace)
        if(.not.changed)then
            error='Could not save the lighting edit for Undo.'
            return
        end if
        call move_lights(pending,document%scene%lights)
        if(replace)call move_panorama(image,document%scene%radiance)
        call clear_document_redo(document)
    end function

    ! A Length link keeps its physical size when the project coordinates are
    ! reinterpreted. Literal distances stay in model coordinates like geometry.
    subroutine stage_material_units(document,model_unit,pending,error)
        type(studio_document_t),intent(in) :: document
        integer,intent(in) :: model_unit
        type(material_library),intent(out) :: pending
        character(:),allocatable,intent(out) :: error

        error=''
        if(document%model_unit==model_unit)return
        if(.not.allocated(document%scene%library%items))return
        associate(items=>document%scene%library%items)
            if(all(items%bindings(distance_channel)==0).and.all(items%bindings(first_mapping)==0).and. &
                all(items%bindings(first_mapping+1)==0))return
        end associate
        pending=document%scene%library
        call resolve_materials(pending,document%patches%design,error,model_unit=model_unit)
    end subroutine

    logical function change_document_units(document,model_unit,display_unit,error) result(changed)
        type(studio_document_t),intent(inout) :: document
        integer,intent(in) :: model_unit,display_unit
        character(:),allocatable,intent(out) :: error
        type(light_set) :: pending
        type(material_library) :: materials
        logical :: linked

        changed=.false.
        error='Choose valid project and display units.'
        if(.not.valid_unit_id(model_unit).or..not.valid_unit_id(display_unit))return
        error=''
        if(document%model_unit==model_unit.and.document%display_unit==display_unit)return
        call stage_material_units(document,model_unit,materials,error)
        if(len(error)>0)return
        linked=.false.
        if(model_unit/=document%model_unit.and.driven_lights(document%scene%lights))then
            pending=document%scene%lights
            call resolve_lights(pending,document%patches%design,model_unit,document%frames,error)
            if(len(error)>0)return
            linked=.not.same_lights(document%scene%lights,pending)
        end if
        changed=record_document_properties(document,'Project units',units=.true.,lights=linked)
        if(.not.changed)then
            error='Could not record the project units in the edit history.'
            return
        end if
        document%model_unit=model_unit
        document%display_unit=display_unit
        if(allocated(materials%items))call move_alloc(materials%items,document%scene%library%items)
        if(linked)call move_lights(pending,document%scene%lights)
    end function

    logical function record_document_properties(document,operation,patches,meshes,units,frames,lights) result(saved)
        type(studio_document_t), intent(inout) :: document
        character(*), intent(in) :: operation
        integer, intent(in), optional :: patches(:,:),meshes(:)
        logical, intent(in), optional :: units,frames,lights
        type(studio_properties_edit) :: edit
        type(studio_property_values) :: values

        call collect_properties(document,values,patches,meshes,units,frames,lights)
        saved=save_property_history(values,edit%payload,document%project_directory)
        if(.not.saved)return
        edit%stamp=next_patch_revision()
        edit%operation=operation
        call append_property_edit(document,edit)
        call clear_document_redo(document)
    end function record_document_properties

    subroutine collect_properties(document,values,patches,meshes,units,frames,lights)
        type(studio_document_t), intent(in) :: document
        type(studio_property_values), intent(out) :: values
        integer, intent(in), optional :: patches(:,:),meshes(:)
        logical, intent(in), optional :: units,frames,lights
        integer :: i

        if(present(lights))then
            if(lights)values%lights=document%scene%lights
        end if
        if(present(frames))then
            if(frames)values%frames=document%frames
        end if
        if(present(units))then
            if(units)values%units=[document%model_unit,document%display_unit]
        end if
        if(present(patches))values%patches=snapshot_scene_properties(document%scene,patches)
        if(present(meshes))then
            allocate(values%meshes(2,size(meshes)))
            do i=1,size(meshes)
                values%meshes(:,i)=[meshes(i),merge(1,0,document%meshes(meshes(i))%visible)]
            end do
        end if
    end subroutine collect_properties

    subroutine append_property_edit(document,edit)
        type(studio_document_t), intent(inout) :: document
        type(studio_properties_edit), intent(in) :: edit

        if(.not.allocated(document%properties_history))allocate(document%properties_history(0))
        document%properties_history=[document%properties_history,edit]
    end subroutine append_property_edit

    integer(int64) function document_properties_undo_stamp(document) result(stamp)
        type(studio_document_t), intent(in) :: document
        integer :: n

        stamp=0
        if(.not.allocated(document%properties_history))return
        n=size(document%properties_history)
        if(n>0)stamp=usable_undo_stamp(document%properties_history(n)%stamp,catalog=document%patches)
    end function document_properties_undo_stamp

    subroutine undo_document_properties(document,inverse,changed,message)
        type(studio_document_t), intent(inout) :: document
        type(studio_properties_edit), intent(out) :: inverse
        logical, intent(out) :: changed
        character(:), allocatable, intent(out) :: message
        type(studio_properties_edit) :: edit
        integer :: n

        n=size(document%properties_history)
        edit=document%properties_history(n)
        call swap_properties(document,edit,inverse,changed,message)
        if(.not.changed)return
        call release_history_blob(edit%payload)
        document%properties_history=document%properties_history(:n-1)
        message=edit%operation//' undone'
    end subroutine undo_document_properties

    subroutine redo_document_properties(document,edit,changed,message)
        type(studio_document_t), intent(inout) :: document
        type(studio_properties_edit), intent(inout) :: edit
        logical, intent(out) :: changed
        character(:), allocatable, intent(out) :: message
        type(studio_properties_edit) :: inverse

        call swap_properties(document,edit,inverse,changed,message)
        if(.not.changed)return
        call append_property_edit(document,inverse)
        call release_history_blob(edit%payload)
        message=edit%operation//' redone'
    end subroutine redo_document_properties

    subroutine swap_properties(document,edit,inverse,changed,message)
        type(studio_document_t), intent(inout) :: document
        type(studio_properties_edit), intent(in) :: edit
        type(studio_properties_edit), intent(out) :: inverse
        logical, intent(out) :: changed
        character(:), allocatable, intent(out) :: message
        type(studio_property_values) :: values,current
        type(material_library) :: materials
        integer :: i

        changed=.false.
        message='Could not read the project property history.'
        if(.not.load_property_history(edit%payload,values))return
        if(any(values%meshes(1,:)<1).or.any(values%meshes(1,:)>document_mesh_count(document)))return
        if(all(values%units>=0))then
            call stage_material_units(document,values%units(1),materials,message)
            if(len(message)>0)return
        end if
        call collect_properties(document,current,values%patches(:2,:),values%meshes(1,:),all(values%units>=0), &
            allocated(values%frames),allocated(values%lights))
        message='Could not write the project property history.'
        if(.not.save_property_history(current,inverse%payload,document%project_directory))return
        inverse%stamp=edit%stamp
        inverse%operation=edit%operation
        if(allocated(values%frames))document%frames=values%frames
        if(allocated(values%lights))call move_lights(values%lights,document%scene%lights)
        if(all(values%units>=0))then
            document%model_unit=values%units(1)
            document%display_unit=values%units(2)
            if(allocated(materials%items))call move_alloc(materials%items,document%scene%library%items)
        end if
        call restore_scene_properties(document%scene,values%patches,document%patches)
        do i=1,size(values%meshes,2)
            document%meshes(values%meshes(1,i))%visible=values%meshes(2,i)==1
        end do
        changed=.true.
        message=''
    end subroutine swap_properties

    subroutine mark_document_saved(document)
        type(studio_document_t), intent(inout) :: document
        integer, allocatable :: targets(:,:)
        integer :: i,meshes

        if(allocated(document%saved_project))deallocate(document%saved_project)
        allocate(document%saved_project)
        targets=project_geometry_targets(document%show_templates,document%patches)
        meshes=document_mesh_count(document)
        associate(saved=>document%saved_project)
            saved%frames=document%frames
            saved%library=document%scene%library
            saved%light=document%scene%light
            saved%lights=document%scene%lights
            if(allocated(document%patches%design))saved%design_stamp=document%patches%design%state
            saved%units=[document%model_unit,document%display_unit]
            saved%multipatch_stamp=multipatch_undo_stamp(document%multipatches,document%patches)
            saved%deletion_stamp=document_deletion_undo_stamp(document)
            allocate(saved%patches(size(targets,2)),saved%mesh_revisions(meshes),saved%mesh_visibility(meshes))
            do i=1,size(targets,2)
                call read_patch_save_state(document,targets(1,i),targets(2,i),saved%patches(i))
            end do
            do i=1,meshes
                saved%mesh_revisions(i)=document%meshes(i)%content_revision
                saved%mesh_visibility(i)=document%meshes(i)%visible
            end do
        end associate
    end subroutine mark_document_saved

    logical function document_has_changes(document) result(changed)
        type(studio_document_t), intent(in) :: document
        type(saved_patch_state) :: current
        integer, allocatable :: targets(:,:)
        integer :: i,meshes

        changed=.false.
        if(.not.allocated(document%saved_project))return
        changed=.true.
        associate(saved=>document%saved_project)
            if(allocated(document%patches%design))then
                if(saved%design_stamp/=document%patches%design%state)return
            else if(saved%design_stamp/=0)then
                return
            end if
            if(.not.saved%frames%equivalent(document%frames))return
            if(.not.same_light(saved%light,document%scene%light))return
            if(.not.same_lights(saved%lights,document%scene%lights))return
            if(.not.same_library(saved%library,document%scene%library))return
            if(any(saved%units/=[document%model_unit,document%display_unit]))return
            if(saved%multipatch_stamp/=multipatch_undo_stamp(document%multipatches,document%patches))return
            if(saved%deletion_stamp/=document_deletion_undo_stamp(document))return
            meshes=document_mesh_count(document)
            if(meshes/=size(saved%mesh_revisions))return
            do i=1,meshes
                if(saved%mesh_revisions(i)/=document%meshes(i)%content_revision)return
                if(saved%mesh_visibility(i).neqv.document%meshes(i)%visible)return
            end do

            targets=project_geometry_targets(document%show_templates,document%patches)
            if(size(targets,2)/=size(saved%patches))return
            do i=1,size(targets,2)
                call read_patch_save_state(document,targets(1,i),targets(2,i),current)
                associate(previous=>saved%patches(i))
                    if(current%kind/=previous%kind.or.current%id/=previous%id.or.current%revision/=previous%revision)return
                    if(any(current%appearance/=previous%appearance))return
                    if(len(current%name)/=len(previous%name).or.current%name/=previous%name)return
                end associate
            end do
        end associate
        changed=.false.
    end function document_has_changes

    subroutine read_patch_save_state(document,kind,id,state)
        type(studio_document_t), intent(in) :: document
        integer, intent(in) :: kind,id
        type(saved_patch_state), intent(out) :: state

        state%kind=kind
        state%id=id
        state%revision=document%patches%patch_revision(kind,id)
        state%name=document%patches%patch_name(kind,id)
        state%appearance=scene_patch_appearance(document%scene,kind,id)
    end subroutine read_patch_save_state

    function document_display_name(document) result(name)
        type(studio_document_t),intent(in) :: document
        character(:),allocatable :: name

        name='Untitled project'
        if(allocated(document%project_path))then
            name=document%project_path(last_path_separator(document%project_path)+1:)
        else if(allocated(document%sample_title))then
            name=document%sample_title
        end if
    end function document_display_name

    subroutine record_document_merge(document,assemblies,meshes,operation,environment)
        type(studio_document_t), intent(inout) :: document
        integer, intent(in) :: assemblies,meshes
        character(*), intent(in) :: operation
        logical,optional,intent(in) :: environment
        type(studio_merge_edit) :: edit

        if(present(environment))edit%environment=environment
        edit%stamp=next_patch_revision()
        edit%patch_stamp=single_patch_undo_stamp(document%patches)
        edit%assemblies=assemblies
        edit%meshes=meshes
        edit%materials=material_slots(document%scene%library)
        edit%lights=light_slots(document%scene%lights)
        edit%operation=operation
        call append_merge_edit(document,edit)
        call clear_document_redo(document)
    end subroutine record_document_merge

    subroutine append_merge_edit(document,edit)
        type(studio_document_t), intent(inout) :: document
        type(studio_merge_edit), intent(in) :: edit

        if(.not.allocated(document%merge_history))allocate(document%merge_history(0))
        document%merge_history=[document%merge_history,edit]
    end subroutine append_merge_edit

    integer(int64) function document_merge_undo_stamp(document) result(stamp)
        type(studio_document_t), intent(in) :: document
        integer :: n

        stamp=0
        if(.not.allocated(document%merge_history))return
        n=size(document%merge_history)
        if(n==0)return
        associate(edit=>document%merge_history(n))
            if(usable_undo_stamp(edit%patch_stamp,catalog=document%patches)==0)return
            stamp=usable_undo_stamp(edit%stamp,catalog=document%patches)
        end associate
    end function document_merge_undo_stamp

    subroutine stage_document_mesh_removal(document,ids,inverse,staged,saved)
        type(studio_document_t), intent(in) :: document
        integer, intent(in) :: ids(:)
        type(studio_mesh_edit), intent(out) :: inverse
        type(studio_mesh_restore), intent(out) :: staged
        logical, intent(out) :: saved
        type(studio_mesh_edit) :: removal

        saved=.true.
        if(size(ids)==0)return
        call capture_document_mesh_edit(document,ids,[integer::],inverse,saved)
        if(.not.saved)return
        call capture_document_mesh_edit(document,[integer::],ids,removal,saved)
        if(saved)call stage_document_mesh_edit(document,removal,staged,saved)
        if(.not.saved)call release_document_mesh_edit(inverse)
    end subroutine stage_document_mesh_removal

    subroutine undo_document_merge(document,message,replay)
        type(studio_document_t), intent(inout) :: document
        character(:), allocatable, intent(out) :: message
        type(studio_merge_replay), intent(out) :: replay
        type(studio_mesh_restore) :: staged
        type(studio_merge_edit) :: edit
        type(studio_property_values) :: imported
        integer :: n,rank,group_count,mesh_count,i,slots,sources
        logical :: saved

        message=''
        if(document_merge_undo_stamp(document)==0_int64)return
        n=size(document%merge_history)
        edit=document%merge_history(n)
        if(single_patch_undo_stamp(document%patches)/=edit%patch_stamp)return
        group_count=count_multipatches(document%multipatches)
        mesh_count=document_mesh_count(document)
        slots=material_slots(document%scene%library)
        sources=light_slots(document%scene%lights)
        if(sources<edit%lights)return
        if(group_count<edit%assemblies.or.mesh_count<edit%meshes.or.slots<edit%materials)return
        ! Only the definitions appended by this merge belong to its Redo entry.
        if(slots>edit%materials)then
            allocate(imported%library)
            imported%library%items=document%scene%library%items(edit%materials+1:)
        end if
        if(sources>edit%lights.or.edit%environment)then
            allocate(imported%lights)
            if(sources>edit%lights)imported%lights%items=document%scene%lights%items(edit%lights+1:)
            if(edit%environment)then
                imported%lights%environment=document%scene%lights%environment
                imported%lights%asset=document%scene%lights%asset
            end if
        end if
        if(allocated(imported%library).or.allocated(imported%lights))then
            if(edit%environment)then
                saved=save_property_history(imported,replay%materials,document%project_directory,document%scene%radiance)
            else
                saved=save_property_history(imported,replay%materials,document%project_directory)
            end if
            if(.not.saved)then
                message='Could not record the imported appearance for Redo.'
                return
            end if
        end if
        if(group_count>edit%assemblies)then
            if(.not.save_group_history(document%multipatches%groups(edit%assemblies+1:)%definition,replay%groups,document%project_directory))then
                message='Could not record the imported assemblies for Redo.'
                return
            end if
        end if
        call stage_document_mesh_removal(document,[(i,i=edit%meshes+1,mesh_count)],replay%meshes,staged,saved)
        if(.not.saved)then
            message='Could not record the imported meshes for Redo.'
            return
        end if
        call undo_single_patch(rank,message,catalog=document%patches,replay=replay%patches)
        if(len(message)>0.or.rank==0)return
        call truncate_multipatches(document%multipatches,edit%assemblies)
        if(sources>edit%lights)document%scene%lights%items=document%scene%lights%items(:edit%lights)
        if(edit%environment)then
            document%scene%lights%environment=environment_definition()
            document%scene%lights%asset=0
            document%scene%radiance%id=0
            document%scene%radiance%revision=0
            if(allocated(document%scene%radiance%pixels))deallocate(document%scene%radiance%pixels)
        end if
        if(mesh_count>edit%meshes)call apply_document_mesh_edit(document,staged)
        if(slots>edit%materials)then
            document%scene%library%items=document%scene%library%items(:edit%materials)
            call release_unused_textures(document%scene)
        end if
        document%merge_history=document%merge_history(:n-1)
        replay%edit=edit
        message=edit%operation//' undone'
    end subroutine undo_document_merge

    subroutine redo_document_merge(document,replay,changed,message)
        type(studio_document_t), intent(inout) :: document
        type(studio_merge_replay), intent(inout) :: replay
        logical, intent(out) :: changed
        character(:), allocatable, intent(out) :: message
        type(multipatch_draft), allocatable :: definitions(:)
        type(studio_mesh_restore) :: staged
        logical :: saved
        type(studio_property_values) :: imported

        changed=.false.
        message='Could not read the project import history.'
        if(material_slots(document%scene%library)/=replay%edit%materials)return
        if(light_slots(document%scene%lights)/=replay%edit%lights)return
        if(replay%materials%recorded())then
            if(.not.load_property_history(replay%materials,imported))return
            if(.not.allocated(imported%library).and..not.allocated(imported%lights))return
        end if
        if(replay%edit%environment.and..not.allocated(imported%radiance))return
        if(replay%groups%recorded())then
            if(.not.load_group_history(replay%groups,definitions))return
        end if
        if(allocated(replay%meshes%prior_ids))then
            call stage_document_mesh_edit(document,replay%meshes,staged,saved)
            if(.not.saved)return
        end if
        if(allocated(imported%library))then
            if(.not.allocated(imported%library%items))return
            call prepare_textures(document%scene%textures,imported%library%items%texture,message)
            if(len(message)>0)return
        end if
        call redo_single_patch(replay%patches,message,document%patches)
        if(len(message)>0)then
            if(allocated(imported%library))call release_unused_textures(document%scene)
            return
        end if
        if(allocated(definitions))call append_multipatch_definitions(document%multipatches,definitions,document%patches,document%meshes)
        if(allocated(replay%meshes%prior_ids))call apply_document_mesh_edit(document,staged)
        if(allocated(imported%library))then
            if(replay%edit%materials==0)then
                call move_alloc(imported%library%items,document%scene%library%items)
            else
                document%scene%library%items=[document%scene%library%items,imported%library%items]
            end if
            call refresh_data_maps(document%scene%library,document%scene%textures)
        end if
        if(allocated(imported%lights))then
            if(replay%edit%environment)then
                document%scene%lights%environment=imported%lights%environment
                document%scene%lights%asset=imported%lights%asset
                call move_panorama(imported%radiance,document%scene%radiance)
            end if
            if(replay%edit%lights==0)then
                call move_alloc(imported%lights%items,document%scene%lights%items)
            else
                document%scene%lights%items=[document%scene%lights%items,imported%lights%items]
            end if
        end if
        call append_merge_edit(document,replay%edit)
        message=replay%edit%operation//' redone'
        changed=.true.
    end subroutine redo_document_merge

    subroutine commit_document_deletion(document,patches,groups,meshes,error)
        type(studio_document_t), intent(inout) :: document
        integer, intent(in) :: patches(:,:),groups(:),meshes(:)
        character(:), allocatable, intent(out) :: error
        type(studio_deletion_edit) :: edit
        type(studio_mesh_restore) :: removal
        type(multipatch_draft), allocatable :: definitions(:)
        integer :: i
        logical :: saved

        edit%groups=groups
        if(size(groups)>0)then
            allocate(definitions(size(groups)))
            do i=1,size(groups)
                definitions(i)=document%multipatches%groups(groups(i))%definition
            end do
            if(.not.save_group_history(definitions,edit%definitions,document%project_directory))then
                error='Could not record the selected multipatches for Undo.'
                return
            end if
        end if
        call stage_document_mesh_removal(document,meshes,edit%meshes,removal,saved)
        if(.not.saved)then
            call release_deletion_edit(edit)
            error='Could not record the affected meshes for Undo.'
            return
        end if
        call remove_single_patches(patches,error,document%patches)
        if(len(error)>0)then
            call release_deletion_edit(edit)
            return
        end if
        if(size(patches,2)>0)edit%patch_stamp=single_patch_undo_stamp(document%patches)
        call erase_multipatch_definitions(document%multipatches,groups)
        if(size(meshes)>0)call apply_document_mesh_edit(document,removal)
        edit%stamp=next_patch_revision()
        call append_deletion_edit(document,edit)
        call clear_document_redo(document)
    end subroutine commit_document_deletion

    subroutine append_deletion_edit(document,edit)
        type(studio_document_t), intent(inout) :: document
        type(studio_deletion_edit), intent(inout) :: edit

        if(.not.allocated(document%deletion_history))allocate(document%deletion_history(0))
        document%deletion_history=[document%deletion_history,edit]
        edit=studio_deletion_edit()
    end subroutine append_deletion_edit

    subroutine release_deletion_edit(edit)
        type(studio_deletion_edit), intent(inout) :: edit

        call release_history_blob(edit%definitions)
        call release_document_mesh_edit(edit%meshes)
        edit=studio_deletion_edit()
    end subroutine release_deletion_edit

    integer(int64) function document_deletion_undo_stamp(document) result(stamp)
        type(studio_document_t), intent(in) :: document
        integer :: n

        stamp=0_int64
        if(.not.allocated(document%deletion_history))return
        n=size(document%deletion_history)
        if(n==0)return
        associate(edit=>document%deletion_history(n))
            if(edit%patch_stamp>0.and.usable_undo_stamp(edit%patch_stamp,catalog=document%patches)==0)return
            stamp=usable_undo_stamp(edit%stamp,catalog=document%patches)
        end associate
    end function document_deletion_undo_stamp

    subroutine undo_document_deletion(document,message,replay)
        type(studio_document_t), intent(inout) :: document
        character(:), allocatable, intent(out) :: message
        type(studio_deletion_replay), intent(out) :: replay
        type(studio_deletion_edit) :: edit
        type(studio_mesh_restore) :: staged
        type(multipatch_draft), allocatable :: definitions(:)
        integer :: n,rank
        logical :: saved

        message='Could not read the deletion history.'
        if(document_deletion_undo_stamp(document)==0_int64)return
        n=size(document%deletion_history)
        edit=document%deletion_history(n)
        if(edit%definitions%recorded())then
            if(.not.load_group_history(edit%definitions,definitions))return
            if(size(definitions)/=size(edit%groups))return
        end if
        if(allocated(edit%meshes%prior_ids))then
            call stage_document_mesh_edit(document,edit%meshes,staged,saved)
            if(.not.saved)return
        end if
        if(edit%patch_stamp>0)then
            if(single_patch_undo_stamp(document%patches)/=edit%patch_stamp)return
            call undo_single_patch(rank,message,catalog=document%patches,replay=replay%patches)
            if(len(message)>0.or.rank==0)return
        end if
        if(allocated(definitions))call insert_multipatch_definitions(document%multipatches,edit%groups,definitions,document%patches,document%meshes)
        if(allocated(edit%meshes%prior_ids))call apply_document_mesh_edit(document,staged)
        document%deletion_history=document%deletion_history(:n-1)
        replay%edit=edit
        message='Deleted objects restored'
    end subroutine undo_document_deletion

    subroutine redo_document_deletion(document,replay,changed,message)
        type(studio_document_t), intent(inout) :: document
        type(studio_deletion_replay), intent(inout) :: replay
        logical, intent(out) :: changed
        character(:), allocatable, intent(out) :: message
        type(studio_mesh_restore) :: staged
        type(studio_mesh_edit) :: removal
        logical :: saved

        changed=.false.
        message='Could not read the deletion history.'
        associate(edit=>replay%edit)
            if(allocated(edit%meshes%prior_ids))then
                removal%prior_ids=[integer::]
                removal%published_ids=edit%meshes%prior_ids
                call stage_document_mesh_edit(document,removal,staged,saved)
                if(.not.saved)return
            end if
            if(edit%patch_stamp>0)then
                call redo_single_patch(replay%patches,message,document%patches)
                if(len(message)>0)return
            end if
            call erase_multipatch_definitions(document%multipatches,edit%groups)
            if(allocated(edit%meshes%prior_ids))call apply_document_mesh_edit(document,staged)
            call append_deletion_edit(document,edit)
        end associate
        changed=.true.
        message='Deletion redone'
    end subroutine redo_document_deletion

    integer function document_mesh_count(document) result(n)
        type(studio_document_t), intent(in) :: document
        n=0
        if(allocated(document%meshes))n=size(document%meshes)
    end function document_mesh_count

    subroutine append_document_mesh(document,mesh)
        type(studio_document_t), intent(inout) :: document
        type(studio_mesh_t), intent(inout) :: mesh
        type(studio_mesh_t), allocatable :: grown(:)
        integer :: i,n

        n=document_mesh_count(document)
        mesh%content_revision=next_patch_revision()
        allocate(grown(n+1))
        do i=1,n
            call move_studio_mesh(document%meshes(i),grown(i))
        end do
        call move_studio_mesh(mesh,grown(n+1))
        call move_alloc(grown,document%meshes)
    end subroutine append_document_mesh

    subroutine remove_document_mesh(document,id)
        type(studio_document_t), intent(inout) :: document
        integer, intent(in) :: id
        type(studio_mesh_t), allocatable :: retained(:)
        integer :: i,j

        if(id<1.or.id>document_mesh_count(document))return
        allocate(retained(size(document%meshes)-1))
        j=0
        do i=1,size(document%meshes)
            if(i==id)cycle
            j=j+1
            call move_studio_mesh(document%meshes(i),retained(j))
        end do
        call move_alloc(retained,document%meshes)
    end subroutine remove_document_mesh

    subroutine record_document_mesh_edit(document,prior_ids,published_id,selection,saved)
        type(studio_document_t), intent(inout) :: document
        integer, intent(in) :: prior_ids(:),published_id,selection
        logical, intent(out), optional :: saved
        type(studio_mesh_edit) :: edit
        logical :: recorded

        call capture_document_mesh_edit(document,prior_ids,pack([published_id],[published_id>0]),edit,recorded)
        if(present(saved))saved=recorded
        if(.not.recorded)return
        edit%stamp=next_patch_revision()
        edit%selection=selection
        call push_mesh_edit(document,edit)
        call clear_document_redo(document)
    end subroutine record_document_mesh_edit

    ! A rebuild replaces the same slots. Automatic updates share the parent
    ! geometry stamp. An explicit Update is one independent mesh edit.
    subroutine record_mesh_updates(document,ids,parent,selection,saved)
        type(studio_document_t),intent(inout) :: document
        integer,intent(in) :: ids(:),selection
        integer(int64),intent(in) :: parent
        logical,intent(out) :: saved
        type(studio_mesh_edit) :: edit

        call capture_document_mesh_edit(document,ids,ids,edit,saved)
        if(.not.saved)return
        edit%stamp=parent
        if(parent==0)edit%stamp=next_patch_revision()
        edit%selection=selection
        call push_mesh_edit(document,edit)
        call clear_document_redo(document)
    end subroutine

    ! Stage both directions before touching geometry. If the geometry edit
    ! fails, neither stack nor any displayed mesh has changed.
    subroutine stage_linked_mesh_history(document,replay,forward,staged,inverse,ok)
        type(studio_document_t),intent(in) :: document
        type(studio_mesh_edit),intent(in) :: replay
        logical,intent(in) :: forward
        type(studio_mesh_restore),intent(out) :: staged
        type(studio_mesh_edit),intent(out) :: inverse
        logical,intent(out) :: ok

        if(forward)then
            call prepare(replay)
        else
            call prepare(document%mesh_history(document%mesh_undo_count))
        end if
    contains
        subroutine prepare(edit)
            type(studio_mesh_edit),intent(in) :: edit
            call stage_document_mesh_edit(document,edit,staged,ok)
            if(.not.ok)return
            call capture_document_mesh_edit(document,edit%published_ids,edit%prior_ids,inverse,ok)
            inverse%stamp=edit%stamp
        end subroutine
    end subroutine

    subroutine apply_linked_mesh_history(document,replay,forward,staged,inverse)
        type(studio_document_t),intent(inout) :: document
        type(studio_mesh_edit),intent(inout) :: replay,inverse
        logical,intent(in) :: forward
        type(studio_mesh_restore),intent(inout) :: staged

        call apply_document_mesh_edit(document,staged)
        if(forward)then
            call push_mesh_edit(document,inverse)
        else
            call release_document_mesh_edit(document%mesh_history(document%mesh_undo_count))
            document%mesh_undo_count=document%mesh_undo_count-1
            replay=inverse
        end if
    end subroutine

    subroutine push_mesh_edit(document,edit)
        type(studio_document_t), intent(inout) :: document
        type(studio_mesh_edit), intent(inout) :: edit
        type(studio_mesh_edit), allocatable :: grown(:)
        integer :: count,capacity

        count=document%mesh_undo_count
        capacity=0
        if(allocated(document%mesh_history))capacity=size(document%mesh_history)
        if(count==capacity)then
            allocate(grown(max(8,2*capacity)))
            if(count>0)grown(:count)=document%mesh_history(:count)
            call move_alloc(grown,document%mesh_history)
        end if
        document%mesh_undo_count=count+1
        document%mesh_history(count+1)=edit
        edit=studio_mesh_edit()
    end subroutine push_mesh_edit

    subroutine clear_document_mesh_history(document)
        type(studio_document_t), intent(inout) :: document
        integer :: i

        do i=1,document%mesh_undo_count
            call release_document_mesh_edit(document%mesh_history(i))
        end do
        if(allocated(document%mesh_history))deallocate(document%mesh_history)
        document%mesh_undo_count=0
    end subroutine clear_document_mesh_history

    subroutine release_document_mesh_edit(edit)
        type(studio_mesh_edit), intent(inout) :: edit

        call release_history_blob(edit%payload)
        edit=studio_mesh_edit()
    end subroutine release_document_mesh_edit

    subroutine capture_document_mesh_edit(document,prior_ids,published_ids,edit,saved)
        type(studio_document_t), intent(in) :: document
        integer, intent(in) :: prior_ids(:),published_ids(:)
        type(studio_mesh_edit), intent(out) :: edit
        logical, intent(out) :: saved
        integer :: unit,status,closed,i

        saved=.false.
        if(.not.valid_mesh_slots(prior_ids,document_mesh_count(document)))return
        edit%prior_ids=prior_ids
        edit%published_ids=published_ids
        if(size(prior_ids)==0)then
            saved=.true.
            return
        end if
        call create_history_blob(edit%payload,unit,status,document%project_directory)
        if(status/=0)return
        do i=1,size(prior_ids)
            call write_session_mesh(unit,document%meshes(prior_ids(i)),status)
            if(status/=0)exit
        end do
        close(unit,iostat=closed)
        saved=status==0.and.closed==0
        if(.not.saved)call release_document_mesh_edit(edit)
    end subroutine capture_document_mesh_edit

    subroutine stage_document_mesh_edit(document,edit,staged,saved)
        type(studio_document_t), intent(in) :: document
        type(studio_mesh_edit), intent(in) :: edit
        type(studio_mesh_restore), intent(out) :: staged
        logical, intent(out) :: saved
        integer :: unit,status,closed,i,mesh_count,retained,total,trailer_status
        character :: extra

        saved=.false.
        if(.not.allocated(edit%prior_ids).or..not.allocated(edit%published_ids))return
        mesh_count=document_mesh_count(document)
        if(.not.valid_mesh_slots(edit%published_ids,mesh_count))return
        retained=mesh_count-size(edit%published_ids)
        if(size(edit%prior_ids)>huge(total)-retained)return
        total=retained+size(edit%prior_ids)
        if(.not.valid_mesh_slots(edit%prior_ids,total))return
        allocate(staged%meshes(total),stat=status)
        if(status/=0)return
        allocate(staged%source_ids(retained),stat=status)
        if(status/=0)return
        allocate(staged%target_ids(retained),stat=status)
        if(status/=0)return
        call available_mesh_slots(mesh_count,edit%published_ids,staged%source_ids)
        call available_mesh_slots(total,edit%prior_ids,staged%target_ids)
        if(size(edit%prior_ids)==0)then
            saved=.true.
            return
        end if
        call open_history_blob(edit%payload,unit,status)
        if(status/=0)return
        do i=1,size(edit%prior_ids)
            call read_session_mesh(unit,staged%meshes(edit%prior_ids(i)),status)
            if(status/=0)exit
        end do
        if(status==0)then
            read(unit,iostat=trailer_status)extra
            status=merge(0,1,trailer_status==iostat_end)
        end if
        close(unit,iostat=closed)
        saved=status==0.and.closed==0
    end subroutine stage_document_mesh_edit

    subroutine apply_document_mesh_edit(document,staged)
        type(studio_document_t), intent(inout) :: document
        type(studio_mesh_restore), intent(inout) :: staged
        integer :: i

        do i=1,size(staged%source_ids)
            call move_studio_mesh(document%meshes(staged%source_ids(i)),staged%meshes(staged%target_ids(i)))
        end do
        call move_alloc(staged%meshes,document%meshes)
        document%mesh_generation=document%mesh_generation+1
    end subroutine apply_document_mesh_edit

    logical function valid_mesh_slots(slots,last) result(valid)
        integer, intent(in) :: slots(:),last
        integer :: i,previous

        valid=.false.
        previous=0
        do i=1,size(slots)
            if(slots(i)<=previous.or.slots(i)>last)return
            previous=slots(i)
        end do
        valid=.true.
    end function valid_mesh_slots

    subroutine available_mesh_slots(count,excluded,remaining)
        integer, intent(in) :: count,excluded(:)
        integer, intent(out) :: remaining(:)
        integer :: id,i,next

        next=1
        i=0
        do id=1,count
            if(next<=size(excluded))then
                if(id==excluded(next))then
                    next=next+1
                    cycle
                end if
            end if
            i=i+1
            remaining(i)=id
        end do
    end subroutine available_mesh_slots

    subroutine swap_document_mesh_edit(document,edit,inverse,changed,message)
        type(studio_document_t), intent(inout) :: document
        type(studio_mesh_edit), intent(in) :: edit
        type(studio_mesh_edit), intent(out) :: inverse
        logical, intent(out) :: changed
        character(:), allocatable, intent(out) :: message
        type(studio_mesh_restore) :: staged

        message='Could not read the mesh history.'
        call stage_document_mesh_edit(document,edit,staged,changed)
        if(.not.changed)return
        message='Could not write the mesh history.'
        call capture_document_mesh_edit(document,edit%published_ids,edit%prior_ids,inverse,changed)
        if(.not.changed)return
        inverse%stamp=edit%stamp
        inverse%selection=edit%selection
        call apply_document_mesh_edit(document,staged)
        message=''
    end subroutine swap_document_mesh_edit

    integer function document_mesh_source_group(document,id) result(group)
        type(studio_document_t), intent(in) :: document
        integer, intent(in) :: id
        integer :: i

        group=0
        if(id<1.or.id>document_mesh_count(document))return
        if(.not.allocated(document%meshes(id)%source_group))return
        ! A deletion can shift group indices. Validate the cached slot before
        ! falling back to the stable source name.
        i=document%meshes(id)%group
        if(i>0.and.i<=count_multipatches(document%multipatches))then
            if(document%multipatches%groups(i)%definition%name==document%meshes(id)%source_group)then
                group=i
                return
            end if
        end if
        do i=1,count_multipatches(document%multipatches)
            if(document%multipatches%groups(i)%definition%name/=document%meshes(id)%source_group)cycle
            group=i
            return
        end do
    end function document_mesh_source_group

    integer(int64) function document_mesh_undo_stamp(document) result(stamp)
        type(studio_document_t), intent(in) :: document

        stamp=0_int64
        if(document%mesh_undo_count==0)return
        stamp=usable_undo_stamp(document%mesh_history(document%mesh_undo_count)%stamp,catalog=document%patches)
    end function document_mesh_undo_stamp

    subroutine undo_document_mesh_edit(document,changed,selection,message,inverse)
        type(studio_document_t), intent(inout) :: document
        logical, intent(out) :: changed
        integer, intent(out) :: selection
        character(:), allocatable, intent(out) :: message
        type(studio_mesh_edit), intent(out), optional :: inverse
        type(studio_mesh_edit) :: edit
        type(studio_mesh_restore) :: staged
        integer :: index

        changed=.false.
        selection=0
        message=''
        if(document_mesh_undo_stamp(document)==0_int64)return
        index=document%mesh_undo_count
        edit=document%mesh_history(index)
        if(present(inverse))then
            call swap_document_mesh_edit(document,edit,inverse,changed,message)
            if(.not.changed)return
        else
            call stage_document_mesh_edit(document,edit,staged,changed)
            if(.not.changed)then
                message='Could not read the mesh history.'
                return
            end if
            call apply_document_mesh_edit(document,staged)
        end if

        selection=edit%selection
        if(size(edit%published_ids)==0)then
            message='Mesh deletion undone'
            if(selection==0)selection=edit%prior_ids(1)
        else if(size(edit%prior_ids)==0)then
            message='Mesh generation undone'
        else
            message='Remeshing undone'
        end if
        call release_document_mesh_edit(document%mesh_history(index))
        document%mesh_undo_count=index-1
    end subroutine undo_document_mesh_edit

    subroutine redo_document_mesh_edit(document,edit,changed,message)
        type(studio_document_t), intent(inout) :: document
        type(studio_mesh_edit), intent(inout) :: edit
        logical, intent(out) :: changed
        character(:), allocatable, intent(out) :: message
        type(studio_mesh_edit) :: inverse

        call swap_document_mesh_edit(document,edit,inverse,changed,message)
        if(.not.changed)return
        call push_mesh_edit(document,inverse)
        call release_document_mesh_edit(edit)
    end subroutine redo_document_mesh_edit

    subroutine remove_construction_mesh(document,stamp,id)
        type(studio_document_t), intent(inout) :: document
        integer(int64), intent(in) :: stamp
        integer, intent(out) :: id

        id=0

        if(stamp<=0.or..not.allocated(document%meshes))return
        id=findloc(document%meshes%construction_stamp,stamp,dim=1)
        call remove_document_mesh(document,id)
    end subroutine remove_construction_mesh

    logical function document_mesh_valid(document,id) result(valid)
        type(studio_document_t), intent(in) :: document
        integer, intent(in) :: id
        integer :: i,group

        valid=.false.
        if(id<1.or.id>document_mesh_count(document))return
        associate(mesh=>document%meshes(id))
            if(.not.allocated(mesh%parts).or..not.mesh%joins_current)return
            if(allocated(mesh%rule))then
                if(.not.mesh_rule_current(mesh%rule,document%patches%design,document%model_unit))return
            end if
            if(mesh%group>0)then
                group=document_mesh_source_group(document,id)
                if(group==0)return
                associate(source=>document%multipatches%groups(group))
                    if(.not.source%validation%valid.or.source%definition%kind/=mesh%kind)return
                    if(size(source%definition%members)/=size(mesh%parts))return
                    if(any(source%definition%members/=mesh%parts%variant))return
                end associate
            end if
            do i=1,size(mesh%parts)
                if(single_patch_mesh_revision(mesh%kind,mesh%parts(i)%variant,catalog=document%patches)/=mesh%parts(i)%revision)return
            end do
        end associate
        valid=.true.
    end function document_mesh_valid

end module studio_document
