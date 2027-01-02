! Headless edits use the same project history, Core validation and Render inputs as Studio.
submodule (forcad_studio_document) forcad_studio_appearance
    use forcad_render, only: material_t => material
    use forcad_studio_lights, only: light_id, light_count, light_fields, world_light, environment_fields
    use forcad_studio_textures, only: texture_dimensions
    use forcad_studio_selection, only: pick_face
    use forcad_studio_materials, only: studio_material, material_count, linked_channels, material_detail_edit, &
        valid_material_name, material_id
    use forcad_studio_scene, only: effective_material, default_material_rgb, commit_studio_material, &
        commit_studio_texture, effective_material_id
    implicit none(type,external)

contains

    ! Definition IDs are project slots, including gaps left by removal.
    module procedure document_materials
        type(studio_document_t), pointer :: native
        integer :: i,n

        native=>self%storage()
        call self%err%reset()
        associate(library=>native%scene%library)
            n=material_count(library)
            allocate(character(64)::names(n))
            if(present(ids))allocate(ids(n))
            n=0
            do i=1,material_slots(library)
                if(library%items(i)%name=='')cycle
                n=n+1
                names(n)=library%items(i)%name
                if(present(ids))ids(n)=i
            end do
        end associate
    end procedure document_materials

    ! Convert only the quantized project channels. Detail channels retain Render precision.
    subroutine read_finish(scene,slot,stored,value)
        type(studio_scene_t), intent(in) :: scene
        integer, intent(in) :: slot
        type(studio_material), intent(in) :: stored
        type(material_t), intent(out) :: value

        if(slot>0)value=scene%library%items(slot)%detail
        if(all(stored%rgb>=0))value%rgb=stored%rgb
        value%opacity=real(stored%opacity,kind(value%opacity))/255
        if(stored%metallic>=0)value%metallic=real(stored%metallic,kind(value%metallic))/100
        if(stored%roughness>=0)value%roughness=real(stored%roughness,kind(value%roughness))/100
    end subroutine read_finish

    module procedure named_material
        type(studio_document_t), pointer :: native
        integer :: slot

        native=>self%storage()
        call self%err%reset()
        slot=material_id(native%scene%library,name)
        if(present(id))id=slot
        if(slot==0)then
            call self%report('material','Choose an existing shared material.')
            return
        end if
        associate(item=>native%scene%library%items(slot))
            call read_finish(native%scene,slot,item%value,value)
            if(present(channels))channels=linked_channels
            if(present(bindings))bindings=item%bindings
        end associate
    end procedure named_material

    subroutine material_selection(native,items,targets,face)
        type(studio_document_t), intent(in) :: native
        type(selection_target_t), intent(in) :: items(:)
        integer, allocatable, intent(out) :: targets(:,:),face

        if(size(items)==1)then
            associate(item=>items(1))
                if(item%rank==3.and.item%feature==pick_face.and.item%is_patch_feature())then
                    if(.not.native%has_patch(3,item%id))return
                    face=item%item
                    targets=reshape([3,item%id],[2,1])
                    return
                end if
            end associate
        end if
        call native%selection_patch_list(items,targets)
    end subroutine material_selection

    module procedure target_material
        type(studio_document_t), pointer :: native
        type(studio_material) :: stored
        type(material_t) :: finish
        integer, allocatable :: targets(:,:),face
        integer :: i,slot,first
        logical :: fallback,initial

        native=>self%storage()
        call self%err%reset()
        call material_selection(native,[item],targets,face)
        if(.not.allocated(targets))then
            call self%report('material','Choose an existing patch, volume face or multipatch.')
            return
        end if
        if(present(mixed))mixed=.false.
        first=0
        initial=.false.
        do i=1,size(targets,2)
            associate(scene=>native%scene,rank=>targets(1,i),index=>targets(2,i))
                slot=effective_material_id(scene,rank,index,face)
                stored=effective_material(scene,rank,index,face)
                call read_finish(scene,slot,stored,finish)
                if(any(stored%rgb<0))finish%rgb=default_material_rgb(:,rank)
                fallback=slot==0.and.all(stored%rgb<0).and.stored%opacity==255.and. &
                    stored%metallic<0.and.stored%roughness<0
                if(allocated(face))fallback=scene%catalog(rank)%entries(index)%face_ids(face)==0
                if(i==1)then
                    first=slot
                    initial=fallback
                    value=finish
                    if(present(id))id=slot
                    if(present(inherited))inherited=fallback
                    if(present(name))then
                        name=''
                        if(slot>0)name=trim(scene%library%items(slot)%name)
                    end if
                else if(slot/=first.or.(fallback.neqv.initial).or..not.value%matches(finish))then
                    if(present(mixed))then
                        mixed=.true.
                    else
                        call self%report('material','This multipatch has mixed finishes. Inspect each member or request mixed.')
                    end if
                    return
                end if
            end associate
        end do
    end procedure target_material

    module procedure document_rename_material
        type(studio_document_t), pointer :: native
        character(:), allocatable :: error
        integer :: targets(2,0)
        logical :: changed

        native=>self%storage()
        changed=commit_studio_material(native%scene,targets,catalog=native%patches,action='rename', &
            name=name,new_name=new_name,error=error)
        if(changed)call clear_document_redo(native)
        call self%report('rename_material',error)
    end procedure document_rename_material

    module procedure document_texture
        type(studio_document_t), pointer :: native
        integer :: slot,dims(2)

        native=>self%storage()
        call self%err%reset()
        slot=material_id(native%scene%library,name)
        if(slot==0)then
            call self%report('texture','Choose an existing shared material.')
            return
        end if
        associate(item=>native%scene%library%items(slot))
            mapping=item%mapping
            dims=texture_dimensions(native%scene%textures,item%texture)
            if(present(pixels))pixels=dims
            if(present(channels))channels=item%detail%channel
            if(present(albedo))albedo=item%detail%albedo
            if(present(anchor))then
                if(item%anchor(1)>0)call anchor%patch(item%anchor(1),item%anchor(2))
            end if
            if(present(field))field=trim(item%field)
            if(present(source))then
                source='none'
                if(item%texture>0)source='image'
                if(item%field/='')source='field'
                if(item%encoded_field)source='baked'
                if(item%texture>0.and.any(dims==0))source='missing'
            end if
        end associate
    end procedure document_texture

    ! Named values create a definition or edit one already assigned to the target.
    module procedure document_set_material
        call edit_material(self, 'set_material', [item], value, name)
    end procedure document_set_material

    module procedure selection_set_material
        call edit_material(self, 'set_material', items%items(), value, name)
    end procedure selection_set_material

    module procedure document_assign_material
        call edit_material(self, 'assign_material', [item], name=name)
    end procedure document_assign_material

    module procedure selection_assign_material
        call edit_material(self, 'assign_material', items%items(), name=name)
    end procedure selection_assign_material

    module procedure document_reset_material
        call edit_material(self, 'reset_material', [item])
    end procedure document_reset_material

    module procedure selection_reset_material
        call edit_material(self, 'reset_material', items%items())
    end procedure selection_reset_material

    subroutine edit_material(self, method, items, value, name)
        class(project_document), target, intent(inout) :: self
        character(*), intent(in) :: method
        type(selection_target_t), intent(in) :: items(:)
        type(material_t), optional, intent(in) :: value
        character(*), optional, intent(in) :: name
        type(material_t) :: detail
        type(material_detail_edit) :: edit
        character(:), allocatable :: error, action
        integer, allocatable :: targets(:,:),face
        integer :: slot,i
        logical :: changed, curves
        type(studio_document_t), pointer :: native

        native => self%storage()
        call material_selection(native,items,targets,face)
        if (.not. allocated(targets)) then
            call self%report(method,'Choose patches, multipatches or one volume face.')
            return
        end if

        if(.not.present(value))then
            action=merge('assign','reset ',present(name))
            changed=commit_studio_material(native%scene,targets,catalog=native%patches,action=action,name=name,face=face,error=error)
        else if(.not.value%is_valid().or.value%binding/=0.or.value%width/=0)then
            call self%report(method,'Supply valid material properties. Use set_texture to bind an image.')
            return
        else if(present(name))then
            slot=material_id(native%scene%library,name)
            action='create'
            if(slot>0)then
                do i=1,size(targets,2)
                    if(effective_material_id(native%scene,targets(1,i),targets(2,i),face)==slot)cycle
                    call self%report(method,'Assign this shared material by name before editing it.')
                    return
                end do
                action='edit'
                if(allocated(face))deallocate(face)
            end if
            edit=material_detail_edit(channel=value%channel,albedo=merge(1,0,value%albedo),strength=value%strength, &
                specular=value%specular,anisotropy=value%anisotropy,clearcoat=value%clearcoat,reflection=value%reflection, &
                transmission=value%transmission,ior=value%ior,absorption_distance=value%absorption_distance,tint=value%tint, &
                boundary=value%boundary,ray_depth=value%ray_depth)
            changed=commit_studio_material(native%scene,targets,nint(value%rgb),nint(255*value%opacity),native%patches, &
                metallic=nint(100*value%metallic),roughness=nint(100*value%roughness),action=action,name=name, &
                detail=edit,face=face,error=error)
        else if(allocated(face))then
            call self%report(method,'Supply a shared material name to finish one volume face.')
            return
        else
            detail%rgb=value%rgb
            detail%opacity=value%opacity
            curves=any(targets(1,:)==1)
            if(.not.curves)then
                detail%roughness=value%roughness
                detail%metallic=value%metallic
            end if
            if(.not.detail%matches(value))then
                call self%report(method,'Curves accept color and opacity. Give detailed surface or volume finishes a name.')
                return
            end if
            if(curves)then
                changed=commit_studio_material(native%scene,targets,nint(value%rgb),nint(255*value%opacity), &
                    native%patches,error=error)
            else
                changed=commit_studio_material(native%scene,targets,nint(value%rgb),nint(255*value%opacity),native%patches, &
                    metallic=nint(100*value%metallic),roughness=nint(100*value%roughness),error=error)
            end if
        end if
        if(changed)call clear_document_redo(native)
        call self%report(method,error)
    end subroutine edit_material

    module procedure document_set_texture
        character(:), allocatable :: error
        logical :: changed
        type(studio_document_t), pointer :: native

        native => self%storage()
        if(present(anchor))then
            if(.not.anchor%is_patch().or..not.self%exists(anchor))then
                call self%report('set_texture','Choose an existing patch as the texture anchor.')
                return
            end if
            changed=commit_studio_texture(native%scene,native%patches,name,error,image=image,mapping=mapping, &
                field=field,anchor=[anchor%rank,anchor%id],pixels=pixels)
        else if(present(image).or.present(mapping).or.present(field).or.present(pixels))then
            changed=commit_studio_texture(native%scene,native%patches,name,error,image=image,mapping=mapping,field=field,pixels=pixels)
        else
            call self%report('set_texture','Supply an image, field, mapping, anchor or pixel count.')
            return
        end if
        if(changed)call clear_document_redo(native)
        call self%report('set_texture',error)
    end procedure document_set_texture

    module procedure document_remove_texture
        character(:), allocatable :: error
        logical :: changed
        type(studio_document_t), pointer :: native

        native => self%storage()
        changed=commit_studio_texture(native%scene,native%patches,name,error,texture=0)
        if(changed)call clear_document_redo(native)
        call self%report('remove_texture',error)
    end procedure document_remove_texture

    module procedure document_lights
        type(studio_document_t), pointer :: native
        integer :: i,n

        native=>self%storage()
        call self%err%reset()
        associate(set=>native%scene%lights)
            n=light_count(set)
            allocate(character(64)::names(n))
            if(present(ids))allocate(ids(n))
            if(present(enabled))allocate(enabled(n))
            n=0
            do i=1,light_slots(set)
                if(set%items(i)%name=='')cycle
                n=n+1
                names(n)=set%items(i)%name
                if(present(ids))ids(n)=i
                if(present(enabled))enabled(n)=set%items(i)%value%visible
            end do
        end associate
    end procedure document_lights

    module procedure document_light
        type(studio_document_t), pointer :: native
        integer :: slot

        native=>self%storage()
        call self%err%reset()
        slot=light_id(native%scene%lights,name)
        if(present(id))id=slot
        if(slot==0)then
            call self%report('light','Choose an existing project light.')
            return
        end if
        associate(item=>native%scene%lights%items(slot))
            value=item%value
            if(present(frame))frame=item%frame
            if(present(world))world=world_light(item,native%frames)
            if(present(fields))fields=light_fields
            if(present(expressions))expressions=item%expression
        end associate
    end procedure document_light

    module procedure document_environment
        type(studio_document_t), pointer :: native

        native=>self%storage()
        call self%err%reset()
        associate(item=>native%scene%lights%environment,map=>native%scene%radiance)
            value=item%value
            if(present(image))image=item%image
            if(present(pixels))then
                pixels=0
                if(item%image>0.and.allocated(map%pixels))pixels=[size(map%pixels,2),size(map%pixels,3)]
            end if
            if(present(fields))fields=environment_fields
            if(present(expressions))expressions=item%expression
        end associate
    end procedure document_environment

    module procedure document_lighting
        type(studio_document_t), pointer :: native

        native=>self%storage()
        call self%err%reset()
        value=native%scene%light
    end procedure document_lighting

    module procedure document_set_light
        call change_light(self,'set_light',name,value,frame)
    end procedure document_set_light

    module procedure document_remove_light
        call change_light(self,'remove_light',name)
    end procedure document_remove_light

    subroutine change_light(self,method,name,value,frame)
        use forcad_render, only: light
        class(project_document), target, intent(inout) :: self
        character(*), intent(in) :: method,name
        type(light), optional, intent(in) :: value
        integer, optional, intent(in) :: frame
        type(light_definition) :: item
        character(:), allocatable :: error
        integer :: id
        logical :: changed
        type(studio_document_t), pointer :: native

        native => self%storage()
        if(.not.valid_material_name(name))then
            call self%report(method,'Choose a light name of up to 64 bytes without leading spaces or control characters.')
            return
        end if
        id=light_id(native%scene%lights,name)
        item%name=name
        if(present(value))then
            item%value=value
            item%frame=merge(-1,0,value%camera)
            if(present(frame))item%frame=frame
        end if
        changed=edit_light_source(native,id,item,.not.present(value),error)
        if(changed)error=''
        call self%report(method,error)
    end subroutine change_light

    module procedure document_set_environment
        type(environment_definition) :: item
        character(:), allocatable :: error
        logical :: changed
        type(studio_document_t), pointer :: native

        native => self%storage()
        item%value=value
        item%image=native%scene%lights%environment%image
        changed=edit_environment(native,item,error,path=path,remove_image=remove_image)
        if(changed)error=''
        call self%report('set_environment',error)
    end procedure document_set_environment

end submodule forcad_studio_appearance
