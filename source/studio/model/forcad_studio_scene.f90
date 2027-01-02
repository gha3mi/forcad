! Cache native patch samples for the 3D scene without changing the active patch.
module forcad_studio_scene
    use, intrinsic :: iso_c_binding, only: c_double
    use, intrinsic :: iso_fortran_env, only: int64
    use forcad_core, only: frame_t => frame
    use forcad_render, only: material_t => material, render_settings, texture_mapping_t => texture_mapping, &
        texture_t => texture, projection_uvw, default_mapping
    use forcad_studio_textures, only: texture_import,texture_store,texture_count,texture_exists,intern_texture,truncate_textures, &
        prepare_textures,release_textures,move_textures
    use forcad_studio_patch, only: single_patch_scene, next_patch_revision, studio_patch_catalog, single_patch_controls
    use forcad_studio_lights, only: light_set,environment_definition,environment_image,move_lights,move_panorama
    use forcad_studio_materials, only: studio_material,material_library,material_definition,material_id,material_slots, &
        append_material,resolve_definition,valid_material_name,linked_channels,first_mapping,material_quantity,same_library,same_light,same_mapping, &
        field_resolution,generate_field,remap_field,clear_field,material_detail_edit,apply_detail,refresh_data_maps, &
        closed_transmission,valid_boundary
    use forcad_studio_history_storage, only: empty_history_blob,history_blob,release_history_blob
    use forcad_studio_property_stream, only: studio_property_values,save_property_history,load_property_history,appearance_fields,patch_fields

    implicit none(type, external)
    private
    integer, parameter :: dp=c_double
    real(dp), parameter, public :: scene_yaw=0.65_dp, scene_pitch=0.56_dp
    integer, parameter, public :: default_material_rgb(3,3)=reshape([242,195,129,76,128,154,108,130,155],[3,3])

    type,extends(studio_material) :: scene_entry
        integer :: material_id=0,face_ids(6)=0
        logical :: visible=.false.
        integer(int64) :: revision=-1_int64
        type(single_patch_scene) :: patch
    end type scene_entry

    type :: scene_catalog
        type(scene_entry), allocatable :: entries(:)
    end type scene_catalog

    type, public :: studio_material_replay
        integer(int64) :: stamp=0
        type(history_blob) :: payload=empty_history_blob
    end type studio_material_replay

    type, public :: studio_material_restore
        private
        type(studio_property_values) :: target
        type(studio_material_replay) :: inverse
        logical :: forward=.false.
    end type studio_material_restore

    type, public :: studio_scene_t
        type(scene_catalog) :: catalog(3)=scene_catalog()
        type(material_library) :: library
        type(texture_store) :: textures
        type(render_settings) :: light
        type(light_set) :: lights
        type(environment_image) :: radiance
        type(studio_material_replay),allocatable,private :: materials(:)
        logical :: framed=.false.
        real(dp) :: center(3)=0.0_dp, span(2)=1.0_dp, radius=1.0_dp
    end type studio_scene_t

    public :: effective_material,material_targets,effective_material_id,commit_studio_texture
    public :: check_material_boundaries
    public :: geometry_center,view_basis,texture_anchor_frame,prepare_texture_anchors
    public :: refresh_studio_scene, studio_scene_is_visible, studio_scene_set_visible, frame_studio_scene
    public :: studio_scene_count, studio_scene_control_position
    public :: studio_scene_set_visibility, project_patch_exists, project_geometry_targets
    public :: set_studio_material,get_studio_material,copy_studio_material,restore_patch_appearance
    public :: commit_studio_light,release_unused_textures
    interface commit_studio_material
        module procedure commit_kind_material,commit_material_targets
    end interface

    public :: project_material_action
    public :: commit_studio_material,studio_material_undo_stamp,undo_studio_material,redo_studio_material,clear_material_history
    public :: push_material_edit,stage_material_history,finish_material_history,record_appearance
    public :: snapshot_scene_properties,restore_scene_properties,move_studio_scene,scene_patch_appearance,scene_has_entry

contains

    subroutine move_studio_scene(source,destination)
        type(studio_scene_t), intent(inout) :: source
        type(studio_scene_t), intent(out) :: destination
        integer :: kind

        do kind=1,size(source%catalog)
            call move_alloc(source%catalog(kind)%entries,destination%catalog(kind)%entries)
        end do
        call move_alloc(source%library%items,destination%library%items)
        call move_lights(source%lights,destination%lights)
        call move_panorama(source%radiance,destination%radiance)
        call move_textures(source%textures,destination%textures)
        call move_alloc(source%materials,destination%materials)
        destination%light=source%light
        destination%framed=source%framed
        destination%center=source%center
        destination%span=source%span
        destination%radius=source%radius
        source=studio_scene_t(library=material_library(),textures=texture_store(),light=render_settings(), &
            lights=light_set(environment=environment_definition()),radiance=environment_image())
    end subroutine move_studio_scene

    logical function project_patch_exists(include_templates,kind,variant,patches) result(present_in_project)
        logical, intent(in) :: include_templates
        type(studio_patch_catalog), intent(in) :: patches
        integer, intent(in) :: kind,variant

        present_in_project=(include_templates.or.variant>2).and.patches%patch_available(kind,variant)
    end function project_patch_exists

    function project_geometry_targets(include_templates,patches,offset,limit,total) result(targets)
        logical, intent(in) :: include_templates
        type(studio_patch_catalog), intent(in) :: patches
        integer, intent(in), optional :: offset,limit
        integer, intent(out), optional :: total
        integer, allocatable :: targets(:,:), catalog(:,:)
        integer :: kind,variant,n,first,capacity,found

        first=0
        if(present(offset))first=max(0,offset)
        capacity=sum([(patches%patch_count(kind),kind=1,3)])
        if(present(limit))capacity=max(0,min(capacity,limit))
        allocate(catalog(2,capacity))
        n=0
        found=0
        do kind=1,3
            do variant=1,patches%patch_count(kind)
                if(.not.project_patch_exists(include_templates,kind,variant,patches))cycle
                found=found+1
                if(found<=first.or.n==capacity)cycle
                n=n+1
                catalog(:,n)=[kind,variant]
            end do
        end do
        if(present(total))total=found
        if(n==capacity)then
            call move_alloc(catalog,targets)
        else
            targets=catalog(:,:n)
        end if
    end function project_geometry_targets

    pure logical function valid_material_edit(rgb,opacity,metallic,roughness) result(valid)
        integer,optional,intent(in) :: rgb(3),opacity,metallic,roughness

        valid=.false.
        if(present(rgb))then
            if(any(rgb<0).or.any(rgb>255))return
        end if
        if(present(opacity))then
            if(opacity<0.or.opacity>255)return
        end if
        if(present(metallic))then
            if(metallic<0.or.metallic>100)return
        end if
        if(present(roughness))then
            if(roughness<0.or.roughness>100)return
        end if
        valid=.true.
    end function valid_material_edit

    pure subroutine apply_material(material,rgb,opacity,metallic,roughness)
        type(studio_material),intent(inout) :: material
        integer,optional,intent(in) :: rgb(3),opacity,metallic,roughness

        if(present(rgb))material%rgb=rgb
        if(present(opacity))material%opacity=opacity
        if(present(metallic))material%metallic=metallic
        if(present(roughness))material%roughness=roughness
    end subroutine apply_material

    subroutine set_studio_material(scene,kind,variant,rgb,opacity,metallic,roughness)
        type(studio_scene_t), intent(inout) :: scene
        integer, intent(in) :: kind,variant
        integer, intent(in), optional :: rgb(3),opacity,metallic,roughness

        if(.not.scene_has_entry(scene,kind,variant))return
        if(kind==1.and.(present(metallic).or.present(roughness)))return
        if(.not.valid_material_edit(rgb,opacity,metallic,roughness))return
        call apply_material(scene%catalog(kind)%entries(variant)%studio_material,rgb,opacity,metallic,roughness)
    end subroutine set_studio_material

    subroutine copy_studio_material(scene,kind,source_id,destination_id,section_face,edge_sides)
        type(studio_scene_t),intent(inout) :: scene
        integer,intent(in) :: kind,source_id,destination_id
        integer,optional,intent(in) :: section_face,edge_sides(2)
        integer :: destination_kind,finishes(2)

        destination_kind=kind
        if(present(edge_sides))then
            if(kind<2.or.kind>3.or.present(section_face))return
            if(kind==3.and.any(edge_sides<1.or.edge_sides>6))return
            destination_kind=1
        end if
        if(present(section_face))then
            if(kind/=3.or.section_face<0.or.section_face>6)return
            destination_kind=2
        end if
        if(.not.scene_has_entry(scene,kind,source_id).or..not.scene_has_entry(scene,destination_kind,destination_id))return
        associate(source=>scene%catalog(kind)%entries(source_id),destination=>scene%catalog(destination_kind)%entries(destination_id))
            destination%studio_material=source%studio_material
            destination%material_id=source%material_id
            if(present(section_face))then
                ! An interior section (face zero) inherits the body material.
                if(section_face>0)then
                    if(source%face_ids(section_face)>0)destination%material_id=source%face_ids(section_face)
                end if
            else if(present(edge_sides).and.kind==3)then
                ! Only inherit a face override if both incident faces agree.
                finishes=source%face_ids(edge_sides)
                where(finishes==0)finishes=source%material_id
                if(finishes(1)==finishes(2))destination%material_id=finishes(1)
            end if
            if(destination_kind/=kind)then
                ! An extracted boundary has no exit face. Keep its evaluated
                ! color and finish without linking it to a closed medium.
                if(destination%material_id>0)then
                    associate(item=>scene%library%items(destination%material_id))
                        if(closed_transmission(item))then
                            destination%studio_material=item%value
                            destination%material_id=0
                        end if
                    end associate
                end if
            else
                destination%face_ids=source%face_ids
            end if
        end associate
    end subroutine copy_studio_material

    function geometry_center(scene,catalog,kinds,ids) result(center)
        type(studio_scene_t),intent(in) :: scene
        type(studio_patch_catalog),intent(in) :: catalog
        integer,intent(in) :: kinds(:),ids(:)
        type(single_patch_controls) :: controls
        real(dp) :: center(3),lower(3),upper(3)
        integer :: i
        lower=huge(1.0_dp)
        upper=-lower
        do i=1,size(ids)
            if(scene_has_entry(scene,kinds(i),ids(i)))then
                associate(entry=>scene%catalog(kinds(i))%entries(ids(i)))
                    if(entry%patch%valid.and.entry%revision==catalog%patch_revision(kinds(i),ids(i)))then
                        lower=min(lower,entry%patch%world_bounds(:,1))
                        upper=max(upper,entry%patch%world_bounds(:,2))
                        cycle
                    end if
                end associate
            end if
            call catalog%read_controls(kinds(i),controls,ids(i))
            if(.not.controls%valid)cycle
            lower=min(lower,minval(controls%points,dim=2))
            upper=max(upper,maxval(controls%points,dim=2))
        end do
        center=0.0_dp
        if(all(upper>=lower))center=0.5_dp*lower+0.5_dp*upper
    end function

    pure logical function scene_has_entry(scene,kind,id) result(found)
        type(studio_scene_t), intent(in) :: scene
        integer,intent(in) :: kind,id
        found=.false.
        if(kind<1.or.kind>size(scene%catalog).or.id<1)return
        if(allocated(scene%catalog(kind)%entries))found=id<=size(scene%catalog(kind)%entries)
    end function scene_has_entry

    pure function scene_patch_appearance(scene,kind,id) result(material)
        type(studio_scene_t), intent(in) :: scene
        integer,intent(in) :: kind,id
        integer :: material(appearance_fields)
        material=0
        material(1:7)=[merge(1,0,id>=2),-1,-1,-1,255,-1,-1]
        if(.not.scene_has_entry(scene,kind,id))return
        associate(entry=>scene%catalog(kind)%entries(id))
            material=[merge(1,0,entry%visible),entry%rgb,entry%opacity,entry%metallic,entry%roughness, &
                entry%material_id,entry%face_ids]
        end associate
    end function scene_patch_appearance

    subroutine restore_patch_appearance(scene,kind,id,fields)
        type(studio_scene_t),intent(inout) :: scene
        integer,intent(in) :: kind,id,fields(appearance_fields)

        associate(entry=>scene%catalog(kind)%entries(id))
            entry%visible=fields(1)==1
            entry%studio_material=studio_material(fields(2:4),fields(5),fields(6),fields(7))
            entry%material_id=fields(8)
            entry%face_ids=fields(9:)
        end associate
    end subroutine restore_patch_appearance

    pure integer function effective_material_id(scene,kind,variant,face) result(id)
        type(studio_scene_t),intent(in) :: scene
        integer,intent(in) :: kind,variant
        integer,optional,intent(in) :: face
        id=0
        if(.not.scene_has_entry(scene,kind,variant))return
        associate(entry=>scene%catalog(kind)%entries(variant))
            id=entry%material_id
            if(present(face))then
                if(face>=1.and.face<=6)then
                    if(entry%face_ids(face)>0)id=entry%face_ids(face)
                end if
            end if
        end associate
        if(id<0.or.id>material_slots(scene%library))id=0
    end function effective_material_id

    pure function effective_material(scene,kind,variant,face) result(value)
        type(studio_scene_t),intent(in) :: scene
        integer,intent(in) :: kind,variant
        integer,optional,intent(in) :: face
        type(studio_material) :: value
        integer :: id
        id=effective_material_id(scene,kind,variant,face)
        if(id>0)then
            value=scene%library%items(id)%value
        else if(scene_has_entry(scene,kind,variant))then
            value=scene%catalog(kind)%entries(variant)%studio_material
        end if
    end function

    subroutine get_studio_material(scene,kind,variant,rgb,opacity,metallic,roughness,face)
        type(studio_scene_t),intent(in) :: scene
        integer,intent(in) :: kind,variant
        integer,intent(out) :: rgb(3),opacity
        integer,intent(out),optional :: metallic,roughness
        integer,intent(in),optional :: face
        type(studio_material) :: value
        value=effective_material(scene,kind,variant,face)
        rgb=value%rgb
        if(any(rgb<0))rgb=default_material_rgb(:,max(1,min(3,kind)))
        opacity=value%opacity
        if(present(metallic))metallic=value%metallic
        if(present(roughness))roughness=value%roughness
    end subroutine

    function material_targets(scene,id,catalog) result(targets)
        type(studio_scene_t),intent(in) :: scene
        integer,intent(in) :: id
        type(studio_patch_catalog),intent(in) :: catalog
        integer,allocatable :: targets(:,:),list(:,:)
        integer :: kind,i,n
        allocate(list(2,catalog%patch_count(2)+catalog%patch_count(3)))
        n=0
        do kind=2,3
            if(.not.allocated(scene%catalog(kind)%entries))cycle
            do i=1,size(scene%catalog(kind)%entries)
                associate(entry=>scene%catalog(kind)%entries(i))
                    if(entry%material_id/=id.and..not.any(entry%face_ids==id))cycle
                    if(.not.catalog%patch_available(kind,i))cycle
                    n=n+1
                    list(:,n)=[kind,i]
                end associate
            end do
        end do
        targets=list(:,:n)
    end function

    ! Only a transition to active closed transmission can invalidate existing
    ! assignments. Check new assignments separately against the staged fields.
    subroutine check_material_boundaries(scene,library,catalog,error)
        type(studio_scene_t),intent(in) :: scene
        type(material_library),intent(in) :: library
        type(studio_patch_catalog),intent(in) :: catalog
        character(:),allocatable,intent(out) :: error
        integer :: i,kind,id

        error=''
        do i=1,material_slots(scene%library)
            if(.not.closed_transmission(library%items(i)))cycle
            if(.not.closed_transmission(scene%library%items(i)))exit
        end do
        if(i>material_slots(scene%library))return
        do kind=2,3
            if(.not.allocated(scene%catalog(kind)%entries))cycle
            do id=1,size(scene%catalog(kind)%entries)
                if(.not.catalog%patch_available(kind,id))cycle
                if(valid_boundary(library,kind,scene_patch_appearance(scene,kind,id)))cycle
                error='Closed transmission requires a whole volume without partial face overrides. Use a thin sheet instead.'
                return
            end do
        end do
    end subroutine

    pure logical function project_material_action(action) result(shared)
        character(*),intent(in) :: action

        select case(action)
        case('edit','bind','rename','remove','lighting','texture')
            shared=.true.
        case default
            shared=.false.
        end select
    end function

    logical function commit_kind_material(scene,kind,variants,rgb,opacity,catalog,saved,metallic,roughness,reset, &
            action,name,face,channel,parameter,error,new_name,detail,model_unit) result(changed)
        type(studio_scene_t),intent(inout) :: scene
        integer,intent(in) :: kind,variants(:)
        integer,intent(in),optional :: rgb(3),opacity,metallic,roughness,face,parameter,model_unit
        type(studio_patch_catalog),intent(inout) :: catalog
        logical,intent(out),optional :: saved
        logical,intent(in),optional :: reset
        character(*),intent(in),optional :: action,name,channel,new_name
        type(material_detail_edit),intent(in),optional :: detail
        character(:),allocatable,intent(out),optional :: error
        integer,allocatable :: selection(:,:)

        allocate(selection(2,size(variants)))
        selection(1,:)=kind
        selection(2,:)=variants
        changed=commit_material_targets(scene,selection,rgb,opacity,catalog,saved,metallic,roughness,reset, &
            action,name,face,channel,parameter,error,new_name,detail,model_unit)
    end function

    logical function commit_material_targets(scene,selection,rgb,opacity,catalog,saved,metallic,roughness,reset, &
            action,name,face,channel,parameter,error,new_name,detail,model_unit) result(changed)
        type(studio_scene_t),intent(inout) :: scene
        integer,intent(in) :: selection(:,:)
        integer,intent(in),optional :: rgb(3),opacity,metallic,roughness,face,parameter,model_unit
        type(studio_patch_catalog),intent(inout) :: catalog
        logical,intent(out),optional :: saved
        logical,intent(in),optional :: reset
        character(*),intent(in),optional :: action,name,channel,new_name
        type(material_detail_edit),intent(in),optional :: detail
        character(:),allocatable,intent(out),optional :: error
        type(studio_property_values) :: before
        type(material_library) :: next
        type(material_definition) :: item
        type(studio_material) :: value
        integer,allocatable :: targets(:,:),patches(:,:)
        integer :: i,id,side,k,kind,n
        logical :: has_values,define
        character(:),allocatable :: op,problem

        changed=.false.
        if(present(saved))saved=.false.
        op='local'
        if(present(action))op=action
        if(present(reset))then
            if(reset)op='reset'
        end if
        ! Edits to a named definition are independent of the current selection.
        ! Validate every destination before staging any assignment or history.
        n=0
        if(.not.project_material_action(op))then
            if(present(error))error='Select available patches or multipatches to change their appearance.'
            n=size(selection,2)
            if(size(selection,1)/=2.or.n==0)return
            do i=1,n
                kind=selection(1,i)
                if(kind<1.or.kind>size(scene%catalog))return
                if(.not.allocated(scene%catalog(kind)%entries))return
                if(selection(2,i)<1.or.selection(2,i)>size(scene%catalog(kind)%entries))return
                if(.not.catalog%patch_available(kind,selection(2,i)))return
            end do
        end if
        side=0
        if(present(face))side=face
        has_values=present(rgb).or.present(opacity).or.present(metallic).or.present(roughness)
        if(any(selection(1,:n)==1))then
            if(present(error))error='Curves support only color and opacity. Select surfaces or volumes for this finish.'
            if((op/='local'.and.op/='reset').or.present(metallic).or.present(roughness))return
        end if
        if(present(error))error='Choose a valid material operation and channel values.'
        if(.not.valid_material_edit(rgb,opacity,metallic,roughness))return
        if(has_values.and.op/='local'.and.op/='edit'.and.op/='create')return
        if(present(detail).and.op/='edit'.and.op/='create')return
        if(op=='edit'.and..not.has_values.and..not.present(detail))return
        if(op/='rename'.and.present(new_name))return
        if(op/='bind'.and.(present(channel).or.present(parameter)))return
        if(present(face))then
            if(present(error))error='Choose one volume and a face from 1 to 6 for Create, Assign or Reset.'
            if(n/=1.or.side<1.or.side>6)return
            if(selection(1,1)/=3)return
            if(op/='create'.and.op/='assign'.and.op/='reset')return
        end if

        define=.false.
        id=0
        select case(op)
        case('local','reset','detach')
            if(present(name))return
        case('create','assign','edit','bind','rename','remove')
            if(present(error))error='Enter a material name of up to 64 bytes.'
            if(.not.present(name))return
            if(.not.valid_material_name(name))return
            id=material_id(scene%library,name)
            if(op=='create')then
                if(present(error))error='This material name is already in use.'
                if(id>0)return
                kind=selection(1,1)
                k=effective_material_id(scene,kind,selection(2,1),side)
                if(k>0)then
                    item=scene%library%items(k)
                    item%bindings=0
                end if
                item%name=name
                item%value=effective_material(scene,kind,selection(2,1),side)
                if(any(item%value%rgb<0))item%value%rgb=default_material_rgb(:,kind)
                id=material_slots(scene%library)+1
            else
                if(present(error))error='Choose an existing project material.'
                if(id==0)return
                item=scene%library%items(id)
            end if
            define=op/='assign'
            select case(op)
            case('edit','create')
                call apply_material(item%value,rgb,opacity,metallic,roughness)
                if(present(opacity))item%bindings(1)=0
                if(present(metallic))item%bindings(2)=0
                if(present(roughness))item%bindings(3)=0
                if(present(detail))then
                    call apply_detail(item,detail,problem)
                    if(len(problem)>0)then
                        if(present(error))error=problem
                        return
                    end if
                end if
            case('bind')
                if(present(error))error='Choose a channel and a project parameter, or zero to unlink.'
                if(.not.present(channel).or..not.present(parameter))return
                k=findloc(linked_channels,channel,dim=1)
                if(k==0.or.parameter<0)return
                item%bindings(k)=parameter
                call resolve_definition(item,catalog%design,problem,model_unit)
                if(len(problem)>0)then
                    if(present(error))error=problem
                    return
                end if
            case('rename')
                if(present(error))error='Enter a new material name of up to 64 bytes.'
                if(.not.present(new_name))return
                if(.not.valid_material_name(new_name))return
                if(item%name==new_name)then
                    if(present(saved))saved=.true.
                    if(present(error))error=''
                    return
                end if
                if(present(error))error='This material name is already in use.'
                if(material_id(scene%library,new_name)>0)return
                item%name=new_name
            case('remove')
                targets=material_targets(scene,id,catalog)
                if(present(error))error='Detach this material from all patches and faces before removing it.'
                if(size(targets,2)>0)return
                deallocate(targets)
                item=material_definition(value=studio_material(),mapping=texture_mapping_t(),detail=material_t())
            case default
                ! Assignment leaves the definition unchanged.
            end select
            if(define)then
                next=scene%library
                if(op=='create')then
                    call append_material(next,item)
                else
                    next%items(id)=item
                    if(closed_transmission(item))then
                        call check_material_boundaries(scene,next,catalog,problem)
                        if(len(problem)>0)then
                            if(present(error))error=problem
                            return
                        end if
                    end if
                end if
            end if
        case default
            return
        end select

        ! Stage the complete edit. A shared definition changes once, irrespective of subscriber count.
        before%patches=snapshot_scene_properties(scene,selection(:,:n))
        patches=before%patches
        do i=1,n
            associate(fields=>patches(3:,i))
                if(side>0)then
                    fields(8+side)=id
                    cycle
                end if
                select case(op)
                case('assign','create')
                    fields(8)=id
                case('reset')
                    fields(2:)=[-1,-1,-1,255,-1,-1,0,0,0,0,0,0,0]
                case('detach','local')
                    if(op=='detach'.and.fields(8)==0)cycle
                    if(op=='local'.and.fields(8)>0)then
                        if(present(error))error='Inspect materials. Edit a shared name only for all its users, or assign a new material to this selection.'
                        return
                    end if
                    value=effective_material(scene,selection(1,i),selection(2,i))
                    call apply_material(value,rgb,opacity,metallic,roughness)
                    fields(2:8)=[value%rgb,value%opacity,value%metallic,value%roughness,0]
                case default
                    return
                end select
            end associate
        end do
        if(present(error))error='Closed transmission requires a whole volume without partial face overrides. Try a thin sheet.'
        do i=1,n
            if(define)then
                if(.not.valid_boundary(next,selection(1,i),patches(3:,i)))return
            else
                if(.not.valid_boundary(scene%library,selection(1,i),patches(3:,i)))return
            end if
        end do
        if(present(error))error=''
        if(define)then
            define=.not.same_library(scene%library,next)
            if(define)before%library=scene%library
        end if
        if(.not.define.and.all(patches==before%patches))then
            if(present(saved))saved=.true.
            return
        end if
        changed=record_appearance(scene,catalog,before)
        if(present(saved))saved=changed
        if(.not.changed)then
            if(present(error))error='Could not record the appearance edit in the history.'
            return
        end if
        if(define)then
            call move_alloc(next%items,scene%library%items)
            if(op=='remove')call release_unused_textures(scene)
            if(present(detail))call refresh_data_maps(scene%library,scene%textures)
        end if
        do i=1,n
            call restore_patch_appearance(scene,selection(1,i),selection(2,i),patches(3:,i))
        end do
    end function commit_material_targets

    logical function record_appearance(scene,catalog,before,image_changed) result(saved)
        type(studio_scene_t),intent(inout) :: scene
        type(studio_patch_catalog),intent(in) :: catalog
        type(studio_property_values),intent(in) :: before
        logical,optional,intent(in) :: image_changed
        type(studio_material_replay) :: edit
        logical :: include_image

        include_image=.false.
        if(present(image_changed))include_image=image_changed
        if(include_image)then
            saved=save_property_history(before,edit%payload,catalog%history_path(),scene%radiance)
        else
            saved=save_property_history(before,edit%payload,catalog%history_path())
        end if
        if(.not.saved)return
        edit%stamp=next_patch_revision()
        call push_material_edit(scene,edit)
    end function record_appearance

    ! On load or revision change, cache only the controls of hidden anchors.
    ! The display grid remains invalid until the user actually shows the patch.
    subroutine prepare_texture_anchors(scene,catalog)
        type(studio_scene_t),intent(inout) :: scene
        type(studio_patch_catalog),intent(in) :: catalog
        type(single_patch_controls) :: controls
        integer(int64) :: revision
        integer :: i,kind,id

        do i=1,material_slots(scene%library)
            kind=scene%library%items(i)%anchor(1)
            if(kind==0)cycle
            id=scene%library%items(i)%anchor(2)
            if(.not.scene_has_entry(scene,kind,id))cycle
            associate(entry=>scene%catalog(kind)%entries(id))
                if(entry%visible.or..not.catalog%patch_available(kind,id))cycle
                revision=catalog%patch_revision(kind,id)
                if(entry%revision==revision.and.allocated(entry%patch%controls))cycle
                call catalog%read_controls(kind,controls,id)
                if(.not.controls%valid)cycle
                entry%patch=single_patch_scene(control_counts=controls%counts)
                call move_alloc(controls%points,entry%patch%controls)
                entry%revision=revision
            end associate
        end do
    end subroutine

    ! Use current native controls even if a hidden anchor is absent from the display cache.
    subroutine texture_anchor_frame(scene,catalog,anchor,placement,valid,linear)
        type(studio_scene_t),intent(in) :: scene
        type(studio_patch_catalog),intent(in) :: catalog
        integer,intent(in) :: anchor(2)
        type(frame_t),intent(out) :: placement
        logical,intent(out) :: valid
        real(dp),optional,intent(in) :: linear(3,3)
        type(single_patch_controls) :: controls
        integer :: kind,id

        valid=.false.
        kind=anchor(1)
        id=anchor(2)
        if(kind<2.or.kind>3)return
        if(.not.catalog%patch_available(kind,id))return
        if(scene_has_entry(scene,kind,id))then
            associate(entry=>scene%catalog(kind)%entries(id))
                if(entry%revision==catalog%patch_revision(kind,id).and.allocated(entry%patch%controls))then
                    call default_mapping%patch_frame(entry%patch%controls,entry%patch%control_counts,placement,valid,linear)
                    return
                end if
            end associate
        end if
        call catalog%read_controls(kind,controls,id)
        if(controls%valid)call default_mapping%patch_frame(controls%points,controls%counts,placement,valid,linear)
    end subroutine

    logical function commit_studio_texture(scene,catalog,name,error,texture,mapping,image,field,anchor,pixels) result(changed)
        integer,optional,intent(in) :: pixels
        type(studio_scene_t),intent(inout) :: scene
        type(studio_patch_catalog),intent(in) :: catalog
        character(*),intent(in) :: name
        character(:),allocatable,intent(out) :: error
        integer,optional,intent(in) :: texture
        type(texture_mapping_t),optional,intent(in) :: mapping
        class(texture_t),optional,intent(inout) :: image
        character(*),optional,intent(in) :: field
        integer,optional,intent(in) :: anchor(2)
        type(frame_t) :: placement
        logical :: valid
        type(studio_property_values) :: before
        type(material_definition) :: item
        integer :: slot,n,previous,k
        logical :: was_volume,volume,new_expression,resize

        changed=.false.
        error='Choose an existing project material.'
        slot=material_id(scene%library,name)
        if(slot==0)return
        item=scene%library%items(slot)
        previous=item%texture
        was_volume=item%mapping%projection==projection_uvw
        error='Choose a project image, an import or a field.'
        if(present(field).and.(present(texture).or.present(image)))return
        if(present(texture))then
            if(present(image))return
            if(texture/=0.and..not.texture_exists(scene%textures,texture))return
            if(texture/=previous)then
                call clear_field(item)
                if(was_volume)item%mapping=texture_mapping_t()
            end if
            item%texture=texture
            if(texture==0)then
                item%mapping=texture_mapping_t()
                item%detail%channel=0
                item%detail%albedo=.true.
            end if
        end if
        if(present(image).and.was_volume)item%mapping=texture_mapping_t()
        if(present(mapping))then
            error='Assign a texture before changing its mapping.'
            if(item%texture==0.and..not.present(image).and..not.present(field))return
            error='Use a valid projection frame, positive tile sizes and finite mapping values.'
            if(.not.mapping%is_valid())return
            item%mapping=mapping
        end if
        if(.not.item%mapping%patch_local)item%anchor=0
        if(present(anchor))then
            if(any(anchor/=0))then
                error='Select a spatial projection and a valid surface or volume anchor.'
                if(.not.item%mapping%patch_local)return
                call texture_anchor_frame(scene,catalog,anchor,placement,valid)
                if(.not.valid)return
            end if
            item%anchor=anchor
        end if
        volume=item%mapping%projection==projection_uvw
        ! A projection change may switch just one axis from a Length to a
        ! Number. Preserve compatible links and detach only changed literals.
        associate(old=>scene%library%items(slot)%mapping)
            if(item%texture==0.or.volume)then
                item%bindings(first_mapping:)=0
            else if(present(mapping))then
                if(mapping%projection/=old%projection)then
                    do k=first_mapping,first_mapping+1
                        if(material_quantity(k,mapping%projection)/=material_quantity(k,old%projection))item%bindings(k)=0
                    end do
                end if
                where(mapping%scale/=old%scale)item%bindings(first_mapping:first_mapping+1)=0
                where(mapping%offset/=old%offset)item%bindings(first_mapping+2:first_mapping+3)=0
                if(mapping%angle/=old%angle)item%bindings(first_mapping+4)=0
            end if
        end associate
        ! Only an explicit formula change can add or rebind Number inputs.
        new_expression=.false.
        if(present(field))then
            error='Enter a field expression or clear the texture.'
            if(len_trim(field)==0)return
            new_expression=field/=item%field
        end if
        resize=.false.
        if(present(pixels))then
            error='Choose a procedural field to edit its resolution.'
            if(present(texture).or.present(image).or.(.not.present(field).and.item%field==''))return
            resize=pixels/=field_resolution(item,scene%textures)
        end if
        if(volume.and..not.new_expression)then
            error='Volume UVW requires a field, not an imported image.'
            if(present(image).or.item%texture/=previous.or.(.not.was_volume.and.item%field==''))return
        end if
        n=texture_count(scene%textures)
        error=''
        if(new_expression)then
            call generate_field(item,field,catalog%design,scene%textures,error,pixels)
        else if(present(image))then
            call intern_texture(scene%textures,image,item%texture,error)
            call clear_field(item)
        else if((volume.neqv.was_volume).or.resize)then
            if(item%field/='')call remap_field(item,scene%textures,error,pixels)
        end if
        if(len(error)>0)return
        if(previous==item%texture)then
            associate(old=>scene%library%items(slot))
                if(item%field==old%field.and.(item%encoded_field.eqv.old%encoded_field).and. &
                    all(item%anchor==old%anchor).and.same_mapping(old%mapping,item%mapping))return
            end associate
        else if(item%texture>0.and.present(texture))then
            call prepare_textures(scene%textures,[item%texture],error)
            if(len(error)>0)return
        end if
        before%library=scene%library
        changed=record_appearance(scene,catalog,before)
        if(.not.changed)then
            call truncate_textures(scene%textures,n)
            call release_unused_textures(scene)
            error='Could not record the texture edit in the history.'
            return
        end if
        scene%library%items(slot)=item
        if(item%anchor(1)>0)call prepare_texture_anchors(scene,catalog)
        if(previous/=0.and.previous/=item%texture)then
            call release_unused_textures(scene)
        else
            call refresh_data_maps(scene%library,scene%textures)
        end if
    end function commit_studio_texture

    ! Library links pin the rendered pixels. History keeps the same IDs even
    ! after the last live link goes away and the pixels are compressed.
    subroutine release_unused_textures(scene,completed)
        type(texture_import),optional,intent(inout) :: completed
        type(studio_scene_t),intent(inout) :: scene

        if(texture_count(scene%textures)==0)return
        if(allocated(scene%library%items))then
            call release_textures(scene%textures,scene%library%items%texture,completed)
        else
            call release_textures(scene%textures,[integer::],completed)
        end if
        call refresh_data_maps(scene%library,scene%textures)
    end subroutine release_unused_textures

    logical function commit_studio_light(scene,catalog,light,error) result(changed)
        type(studio_scene_t),intent(inout) :: scene
        type(studio_patch_catalog),intent(in) :: catalog
        type(render_settings),intent(in) :: light
        character(:),allocatable,intent(out) :: error
        type(studio_property_values) :: before

        changed=.false.
        error='Use ±8 stops, intensity and RGB gains from 0 to 8, compression from 0 to 1, a nonzero direction and positive range.'
        if(.not.light%is_valid())return
        error=''
        if(same_light(scene%light,light))return
        before%light=scene%light
        changed=record_appearance(scene,catalog,before)
        if(.not.changed)then
            error='Could not record the lighting edit in the history.'
            return
        end if
        scene%light=light
    end function commit_studio_light

    integer(int64) function studio_material_undo_stamp(scene,catalog) result(stamp)
        type(studio_scene_t),intent(in) :: scene
        type(studio_patch_catalog), intent(in) :: catalog
        integer :: n

        stamp=0
        if(.not.allocated(scene%materials))return
        n=size(scene%materials)
        if(n>0)stamp=catalog%usable_undo_stamp(scene%materials(n)%stamp)
    end function studio_material_undo_stamp

    subroutine push_material_edit(scene,edit)
        type(studio_scene_t), intent(inout) :: scene
        type(studio_material_replay), intent(in) :: edit

        if(.not.allocated(scene%materials))allocate(scene%materials(0))
        scene%materials=[scene%materials,edit]
    end subroutine push_material_edit

    ! Prepare both directions before a parameter edit touches geometry. An
    ! Undo without a Redo destination does not need an inverse history file.
    logical function stage_material_history(scene,catalog,replay,forward,staged) result(ready)
        type(studio_scene_t), intent(inout) :: scene
        type(studio_patch_catalog), intent(in) :: catalog
        type(studio_material_replay), intent(in), optional :: replay
        logical, intent(in) :: forward
        type(studio_material_restore), intent(out) :: staged
        type(studio_material_replay) :: edit
        type(studio_property_values) :: current
        character(:),allocatable :: error

        ready=.false.
        staged%forward=forward
        if(forward)then
            if(.not.present(replay))return
            edit=replay
        else
            if(studio_material_undo_stamp(scene,catalog)==0)return
            edit=scene%materials(size(scene%materials))
        end if
        associate(target=>staged%target,inverse=>staged%inverse)
            if(.not.load_property_history(edit%payload,target))return
            if(present(replay))then
                if(allocated(target%light))current%light=scene%light
                if(allocated(target%lights))current%lights=scene%lights
                if(allocated(target%library))current%library=scene%library
                if(size(target%patches,2)>0)current%patches=snapshot_scene_properties(scene,target%patches(:2,:))
                if(allocated(target%radiance))then
                    if(.not.save_property_history(current,inverse%payload,catalog%history_path(),scene%radiance))return
                else
                    if(.not.save_property_history(current,inverse%payload,catalog%history_path()))return
                end if
                inverse%stamp=edit%stamp
            end if
            if(allocated(target%library))then
                if(allocated(target%library%items))then
                    call prepare_textures(scene%textures,target%library%items%texture,error)
                    if(len(error)>0)then
                        call release_history_blob(inverse%payload)
                        return
                    end if
                end if
            end if
        end associate
        ready=.true.
    end function stage_material_history

    subroutine finish_material_history(scene,catalog,replay,staged,changed)
        type(studio_scene_t),intent(inout) :: scene
        type(studio_patch_catalog),intent(in) :: catalog
        type(studio_material_replay),intent(inout),optional :: replay
        type(studio_material_restore),intent(inout) :: staged
        logical,intent(in) :: changed
        integer :: n

        if(.not.changed)then
            call release_history_blob(staged%inverse%payload)
            if(allocated(staged%target%library))call release_unused_textures(scene)
            return
        end if
        associate(target=>staged%target)
            if(allocated(target%library))then
                call move_alloc(target%library%items,scene%library%items)
                call prepare_texture_anchors(scene,catalog)
                call release_unused_textures(scene)
            end if
            if(allocated(target%light))scene%light=target%light
            if(allocated(target%lights))call move_lights(target%lights,scene%lights)
            if(allocated(target%radiance))call move_panorama(target%radiance,scene%radiance)
            call restore_scene_properties(scene,target%patches,catalog)
        end associate
        if(staged%forward)then
            call push_material_edit(scene,staged%inverse)
            call release_history_blob(replay%payload)
        else
            n=size(scene%materials)
            call release_history_blob(scene%materials(n)%payload)
            scene%materials=scene%materials(:n-1)
            if(present(replay))replay=staged%inverse
        end if
    end subroutine finish_material_history

    subroutine undo_studio_material(scene,catalog,replay)
        type(studio_scene_t), intent(inout) :: scene
        type(studio_patch_catalog), intent(in) :: catalog
        type(studio_material_replay), intent(out), optional :: replay
        type(studio_material_restore) :: staged

        if(.not.stage_material_history(scene,catalog,replay,.false.,staged))return
        call finish_material_history(scene,catalog,replay,staged,.true.)
    end subroutine undo_studio_material

    logical function redo_studio_material(scene,replay,catalog) result(changed)
        type(studio_scene_t), intent(inout) :: scene
        type(studio_material_replay), intent(inout) :: replay
        type(studio_patch_catalog), intent(in) :: catalog
        type(studio_material_restore) :: staged

        changed=stage_material_history(scene,catalog,replay,.true.,staged)
        if(changed)call finish_material_history(scene,catalog,replay,staged,.true.)
    end function redo_studio_material

    subroutine clear_material_history(scene)
        type(studio_scene_t), intent(inout) :: scene
        integer :: i

        if(.not.allocated(scene%materials))return
        do i=1,size(scene%materials)
            call release_history_blob(scene%materials(i)%payload)
        end do
        deallocate(scene%materials)
    end subroutine clear_material_history

    function snapshot_scene_properties(scene,targets) result(values)
        type(studio_scene_t), intent(in) :: scene
        integer, intent(in) :: targets(:,:)
        integer :: values(patch_fields,size(targets,2)),i,kind,id

        do i=1,size(targets,2)
            kind=targets(1,i)
            id=targets(2,i)
            values(:,i)=[kind,id,scene_patch_appearance(scene,kind,id)]
        end do
    end function snapshot_scene_properties

    subroutine restore_scene_properties(scene,values,catalog)
        type(studio_scene_t), intent(inout) :: scene
        integer, intent(in) :: values(:,:)
        type(studio_patch_catalog), intent(in) :: catalog
        integer :: i,kind,id
        logical :: visibility_changed,visible

        do i=1,size(values,2)
            kind=values(1,i)
            id=values(2,i)
            if(.not.catalog%patch_available(kind,id))cycle
            if(allocated(scene%catalog(kind)%entries))then
                if(id<=size(scene%catalog(kind)%entries))cycle
            end if
            call refresh_studio_scene(scene,catalog)
            exit
        end do

        visibility_changed=.false.
        do i=1,size(values,2)
            kind=values(1,i)
            id=values(2,i)
            if(.not.catalog%patch_available(kind,id))cycle
            visible=values(3,i)==1
            if(scene%catalog(kind)%entries(id)%visible.neqv.visible)visibility_changed=.true.
            call restore_patch_appearance(scene,kind,id,values(3:,i))
        end do
        if(visibility_changed)call refresh_studio_scene(scene,catalog)
    end subroutine restore_scene_properties

    subroutine refresh_studio_scene(scene,catalog)
        type(studio_scene_t), intent(inout) :: scene
        type(studio_patch_catalog), intent(in) :: catalog
        type(scene_entry), allocatable :: resized(:)
        integer :: kind,variant,n,previous_count,retained
        integer(int64) :: revision

        do kind=1,size(scene%catalog)
            n=catalog%patch_count(kind)
            associate(group=>scene%catalog(kind))
                previous_count=0
                if(allocated(group%entries))previous_count=size(group%entries)
                if(n/=previous_count)then
                    allocate(resized(n))
                    retained=min(n,previous_count)
                    do variant=1,retained
                        call move_scene_entry(group%entries(variant),resized(variant))
                    end do
                    do variant=retained+1,n
                        resized(variant)%visible=variant>=2
                    end do
                    call move_alloc(resized,group%entries)
                end if
                do variant=1,n
                    if(.not.catalog%patch_available(kind,variant))then
                        group%entries(variant)%patch=single_patch_scene()
                        group%entries(variant)%revision=-1_int64
                        cycle
                    end if
                    if(.not.group%entries(variant)%visible)cycle
                    revision=catalog%patch_revision(kind,variant)
                    if(group%entries(variant)%revision==revision.and.group%entries(variant)%patch%valid)cycle
                    call catalog%read_scene(kind,group%entries(variant)%patch,variant)
                    group%entries(variant)%revision=revision
                end do
            end associate
        end do
        call prepare_texture_anchors(scene,catalog)
        if(studio_scene_count(scene)==0)scene%framed=.false.
        if(.not.scene%framed)call frame_studio_scene(scene)
    end subroutine refresh_studio_scene

    subroutine move_scene_entry(source,destination)
        type(scene_entry), intent(inout) :: source
        type(scene_entry), intent(out) :: destination
        integer :: axis

        destination%visible=source%visible
        destination%revision=source%revision
        destination%studio_material=source%studio_material
        destination%material_id=source%material_id
        destination%face_ids=source%face_ids
        associate(from=>source%patch,to=>destination%patch)
            to%valid=from%valid
            to%dimension=from%dimension
            to%variant=from%variant
            to%degree=from%degree
            to%sample_counts=from%sample_counts
            to%control_counts=from%control_counts
            to%bounds=from%bounds
            to%world_bounds=from%world_bounds
            call move_alloc(from%points,to%points)
            call move_alloc(from%controls,to%controls)
            call move_alloc(from%diagnostic,to%diagnostic)
            do axis=1,size(from%axes)
                call move_alloc(from%axes(axis)%knots,to%axes(axis)%knots)
            end do
        end associate
    end subroutine move_scene_entry

    pure logical function studio_scene_is_visible(scene,kind,variant,catalog) result(visible)
        type(studio_scene_t), intent(in) :: scene
        integer, intent(in) :: kind,variant
        type(studio_patch_catalog), intent(in) :: catalog

        visible=.false.
        if(.not.catalog%patch_available(kind,variant))return
        visible=variant>=2
        if(scene_has_entry(scene,kind,variant))visible=scene%catalog(kind)%entries(variant)%visible
    end function studio_scene_is_visible

    subroutine studio_scene_set_visible(scene,kind,variant,visible,catalog)
        type(studio_scene_t), intent(inout) :: scene
        integer, intent(in) :: kind,variant
        logical, intent(in) :: visible
        type(studio_patch_catalog), intent(in) :: catalog

        if(.not.catalog%patch_available(kind,variant))return
        if(.not.allocated(scene%catalog(kind)%entries))call refresh_studio_scene(scene,catalog)
        if(variant>size(scene%catalog(kind)%entries))call refresh_studio_scene(scene,catalog)
        if(scene%catalog(kind)%entries(variant)%visible.eqv.visible)return
        scene%catalog(kind)%entries(variant)%visible=visible
        call refresh_studio_scene(scene,catalog)
    end subroutine studio_scene_set_visible

    subroutine studio_scene_set_visibility(scene,visible,kind,variants,catalog)
        type(studio_scene_t),intent(inout)::scene
        logical,intent(in)::visible
        integer,intent(in),optional::kind,variants(:)
        type(studio_patch_catalog), intent(in) :: catalog
        integer::rank,variant

        call refresh_studio_scene(scene,catalog)
        do rank=1,size(scene%catalog)
            do variant=1,size(scene%catalog(rank)%entries)
                if(.not.catalog%patch_available(rank,variant))cycle
                scene%catalog(rank)%entries(variant)%visible=visible
                if(.not.present(kind).or..not.present(variants))cycle
                if(rank==kind.and.any(variants==variant))scene%catalog(rank)%entries(variant)%visible=.true.
            end do
        end do
        call refresh_studio_scene(scene,catalog)
    end subroutine studio_scene_set_visibility

    pure integer function studio_scene_count(scene) result(n)
        type(studio_scene_t), intent(in) :: scene
        integer :: kind

        n=0
        do kind=1,size(scene%catalog)
            if(.not.allocated(scene%catalog(kind)%entries))cycle
            n=n+count(scene%catalog(kind)%entries%visible.and.scene%catalog(kind)%entries%patch%valid)
        end do
    end function studio_scene_count

    logical function studio_scene_control_position(scene,kind,variant,point,position,catalog) result(available)
        type(studio_scene_t), intent(in) :: scene
        integer, intent(in) :: kind,variant,point
        real(dp), intent(out) :: position(3)
        type(studio_patch_catalog), intent(in) :: catalog

        available=.false.
        position=0.0_dp
        if(.not.scene_has_entry(scene,kind,variant))return
        if(.not.studio_scene_is_visible(scene,kind,variant,catalog))return
        associate(patch=>scene%catalog(kind)%entries(variant)%patch)
            if(.not.patch%valid.or..not.allocated(patch%controls))return
            if(point<1.or.point>size(patch%controls,2))return
            position=patch%controls(:,point)
        end associate
        available=.true.
    end function studio_scene_control_position

    pure function view_basis(yaw,pitch,axes) result(basis)
        real(dp),intent(in) :: yaw,pitch
        real(dp),optional,intent(in) :: axes(3,3)
        real(dp) :: basis(3,3),sy,cy,sp,cp

        sy=sin(yaw); cy=cos(yaw)
        sp=sin(pitch); cp=cos(pitch)
        basis(1,:)=[cy,-sy,0.0_dp]
        basis(2,:)=[-sp*sy,-sp*cy,-cp]
        basis(3,:)=[-cp*sy,-cp*cy,sp]
        if(present(axes))basis=matmul(basis,transpose(axes))
    end function view_basis

    subroutine frame_studio_scene(scene,projection,kind,variant,members,include_controls,control_target)
        type(studio_scene_t), intent(inout) :: scene
        real(dp), intent(in), optional :: projection(3,3)
        integer, intent(in), optional :: kind,variant,members(:),control_target(2)
        logical, intent(in), optional :: include_controls
        real(dp) :: lower(3),upper(3),lower_view(3),upper_view(3),basis(3,3),half(3)
        integer :: rank,id
        logical :: selected_only,found,controls,frame_controls

        if(present(variant).and.present(members))return
        if(present(kind).neqv.(present(variant).or.present(members)))return
        selected_only=present(kind)
        controls=.false.
        if(present(include_controls))controls=include_controls
        if(.not.selected_only.and.studio_scene_count(scene)==0)then
            scene%framed=.false.
            return
        end if
        basis=view_basis(scene_yaw,scene_pitch)
        if(present(projection))basis=projection
        lower=huge(1.0_dp); lower_view=huge(1.0_dp)
        upper=-huge(1.0_dp); upper_view=-huge(1.0_dp)
        found=.false.
        do rank=1,size(scene%catalog)
            if(selected_only)then
                if(rank/=kind)cycle
            end if
            if(.not.allocated(scene%catalog(rank)%entries))cycle
            do id=1,size(scene%catalog(rank)%entries)
                if(present(variant))then
                    if(id/=variant)cycle
                else if(present(members))then
                    if(.not.any(members==id))cycle
                end if
                associate(entry=>scene%catalog(rank)%entries(id))
                    if(.not.entry%visible.or..not.entry%patch%valid)cycle
                    found=.true.
                    call include_points(entry%patch%points,basis,lower,upper,lower_view,upper_view)
                    frame_controls=controls
                    if(present(control_target))frame_controls=controls.and.all(control_target==[rank,id])
                    if(frame_controls)call include_points(entry%patch%controls,basis,lower,upper,lower_view,upper_view)
                end associate
            end do
        end do
        if(.not.found)return
        half=0.5_dp*(upper-lower)
        scene%center=matmul(transpose(basis),lower_view+0.5_dp*(upper_view-lower_view))
        if(any(upper>lower))then
            scene%radius=max(norm2(half),sqrt(tiny(1.0_dp)))
            scene%span=max(upper_view(:2)-lower_view(:2),0.12_dp*scene%radius)
        else if(.not.scene%framed)then
            scene%radius=norm2([5.0_dp,5.0_dp,5.0_dp])
            scene%span=10.0_dp
        end if
        scene%framed=.true.
    end subroutine frame_studio_scene

    subroutine include_points(points,basis,lower,upper,lower_view,upper_view)
        real(dp), intent(in) :: points(:,:),basis(3,3)
        real(dp), intent(inout) :: lower(3),upper(3),lower_view(3),upper_view(3)
        real(dp) :: point(3),projected(3)
        integer :: i

        do i=1,size(points,2)
            point=points(:,i)
            projected=matmul(basis,point)
            lower=min(lower,point)
            upper=max(upper,point)
            lower_view=min(lower_view,projected)
            upper_view=max(upper_view,projected)
        end do
    end subroutine include_points

end module forcad_studio_scene
