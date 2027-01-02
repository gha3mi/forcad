module test_studio_project_file
    use test_studio_checks, only: check_result, require_result, setup_failed, fail_case
    use forcad_studio_units, only: radians_per_degree, unit_cm, unit_mm
    use forunittest, only: unit_tests
    use forcad_core, only: rk
    use forcad_render, only: render_settings
    use forcad_studio_construction, only: construct_studio_primitive
    use forcad_studio_core_primitives, only: box_shape
    use forcad_studio_document, only: studio_document_t
    use forcad_studio_project_file, only: save_project_document, open_project_document, reset_project_document
    use forcad_studio_scene, only: refresh_studio_scene, get_studio_material, set_studio_material, &
        scene_patch_appearance, restore_patch_appearance
    use forcad_studio_materials, only: material_library, read_materials, write_materials, material_slots, same_light
    use forcad_studio_parametric, only: manage_parameter
    use forcad_studio_property_stream, only: appearance_fields
    use forcad_studio_project_stream, only: integer_units, real_units
    implicit none(type, external)
    private
    integer, parameter, public :: project_file_checks = 176
    character(*), parameter :: check_group = 'studio_project_file'
    public :: run_project_file_tests

contains

    subroutine run_project_file_tests(ut, ti, output_dir)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        character(*), intent(in) :: output_dir

        type(studio_document_t) :: doc, loaded
        type(material_library) :: definitions
        integer :: fields(appearance_fields), binding
        logical :: changed
        character(:), allocatable :: error, project
        character(len('ForCAD Studio project')) :: signature
        integer :: rank, id, unit, status, file_version
        integer :: metadata(14), design_unit, position, bytes, rgb(3), opacity, metallic, roughness
        character(:), allocatable :: records

        project = output_dir//'round trip.fcad'
        call reset_project_document(doc,.false.)
        doc%model_unit = unit_cm
        doc%display_unit = unit_mm
        call construct_studio_primitive(box_shape,'Saved solid', [0.0_rk, 0.0_rk, 0.0_rk], &
            [2.0_rk, 3.0_rk, 4.0_rk], rank, id, error, doc%patches)
        call save_project_document(doc, project, error, remember_path=.true.)
        call ut%test(ti)%check(name="FCAD saves to a path containing a space", group="studio_project_file", &
            res=len(error), expected=0)
        ti = ti + 1
        call ut%test(ti)%check(name="Saved model is clean", group="studio_project_file", &
            res=doc%modified(), expected=.false.)
        ti = ti + 1
        call open_project_document(loaded, project, error)
        call ut%test(ti)%check(name="FCAD reopens in a separate document", group="studio_project_file", &
            res=len(error), expected=0)
        ti = ti + 1
        call ut%test(ti)%check(name="Project keeps length units", group="studio_project_file", &
            res=[loaded%model_unit, loaded%display_unit], expected=[unit_cm, unit_mm])
        ti = ti + 1
        call ut%test(ti)%check(name="Project keeps geometry identity", group="studio_project_file", &
            res=loaded%patches%patch_name(3, id)=='Saved solid', expected=.true.)
        ti = ti + 1

        open(newunit=unit, file=project, status='old', access='stream', form='unformatted', action='readwrite')
        read(unit) signature, file_version
        call ut%test(ti)%check(name="FCAD writes the current header", group="studio_project_file", &
            res=signature=='ForCAD Studio project' .and. file_version==20, expected=.true.)
        ti = ti + 1
        read(unit) metadata, design_unit
        if (.not. require_result(ut, ti, check_group, 'Unlinked geometry has no design', &
            design_unit == -1)) return
        write(unit,pos=1) signature, huge(file_version)
        close(unit)
        call open_project_document(loaded, project, error)
        call ut%test(ti)%check(name="FCAD rejects an unknown format version", group="studio_project_file", &
            res=index(error,'version is unsupported')>0, expected=.true.)
        ti = ti + 1

        open(newunit=unit,file=project,status='old',access='stream',form='unformatted',action='readwrite')
        write(unit,pos=1) signature, 19
        close(unit)
        call open_project_document(loaded,project,error)
        call check_result(ut,ti,check_group,'An earlier FCAD version cannot replace the active project', &
            index(error,'version is unsupported')>0.and.loaded%patches%patch_name(3,id)=='Saved solid')

        open(newunit=unit, file=output_dir//'invalid.fcad', status='replace', action='write')
        write(unit,'(a)') 'invalid project'
        close(unit)
        call open_project_document(loaded, output_dir//'invalid.fcad', error)
        call ut%test(ti)%check(name="Malformed project is rejected", group="studio_project_file", &
            res=len(error)>0, expected=.true.)
        ti = ti + 1
        call ut%test(ti)%check(name="Failed open preserves the current document", group="studio_project_file", &
            res=loaded%patches%patch_available(3, id), expected=.true.)
        ti = ti + 1
        call refresh_studio_scene(doc%scene,doc%patches)
        call set_studio_material(doc%scene,3,id,[45,67,89],170,roughness=0)
        call save_project_document(doc,project,error)
        if (setup_failed(ut, ti, check_group, error)) return
        call open_project_document(loaded,project,error)
        call get_studio_material(loaded%scene,3,id,rgb,opacity,metallic,roughness)
        call ut%test(ti)%check(name="An explicit zero finish remains distinct from an unset property",group="studio_project_file", &
            res=len(error)==0.and.all(rgb==[45,67,89]).and.opacity==170.and.metallic==-1.and.roughness==0,expected=.true.)
        ti=ti+1
        open(newunit=unit,file=project,status='old',access='stream',form='unformatted',action='readwrite')
        inquire(unit,size=bytes)
        allocate(character(bytes)::records)
        read(unit)records
        position=index(records,'Saved solid')
        if (.not.require_result(ut,ti,check_group,'Locate saved patch properties',position>0)) return
        position=position+len('Saved solid')
        write(unit,pos=position+5*integer_units)101
        close(unit)
        call open_project_document(loaded,project,error)
        call get_studio_material(loaded%scene,3,id,rgb,opacity,metallic,roughness)
        call ut%test(ti)%check(name="Invalid finish rejects the file and keeps the open project",group="studio_project_file", &
            res=len(error)>0.and.metallic==-1.and.roughness==0.and.all(rgb==[45,67,89]),expected=.true.)
        ti=ti+1

        allocate(doc%scene%library%items(3))
        doc%scene%library%items(1)%name='Panel'
        doc%scene%library%items(1)%value%rgb=[41,65,112]
        doc%scene%library%items(1)%value%roughness=44
        doc%scene%library%items(3)%name='Trim'
        doc%scene%library%items(3)%value%rgb=[200,55,61]
        fields=scene_patch_appearance(doc%scene,3,id)
        fields(8)=1
        fields(9)=3
        fields(14)=1
        call restore_patch_appearance(doc%scene,3,id,fields)
        call save_project_document(doc,project,error,remember_path=.true.)
        if (setup_failed(ut, ti, check_group, error)) return
        doc%scene%library%items(1)%name='Renamed'
        call ut%test(ti)%check(name="Renaming a definition alone marks the document dirty",group="studio_project_file", &
            res=doc%modified(),expected=.true.)
        ti=ti+1
        doc%scene%library%items(1)%name='Panel'
        call ut%test(ti)%check(name="Restoring the original definition clears the change",group="studio_project_file", &
            res=doc%modified(),expected=.false.)
        ti=ti+1
        call open_project_document(loaded,project,error)
        if (setup_failed(ut, ti, check_group, error)) return
        call ut%test(ti)%check(name="Shared patch and face assignments survive reopening",group="studio_project_file", &
            res=scene_patch_appearance(loaded%scene,3,id),expected=fields)
        ti=ti+1
        if (.not. require_result(ut, ti, check_group, 'Verify stable material slots', &
            material_slots(loaded%scene%library) == 3)) return
        associate(items=>loaded%scene%library%items)
            call ut%test(ti)%check(name="Named finishes keep stable IDs across a deleted slot",group="studio_project_file", &
                res=items(1)%name=='Panel'.and.items(1)%value%roughness==44.and.items(2)%name==''.and. &
                    items(3)%name=='Trim'.and.all(items(3)%value%rgb==[200,55,61]),expected=.true.)
            ti=ti+1
        end associate
        open(newunit=unit,file=project,status='old',access='stream',form='unformatted',action='readwrite')
        read(unit) signature,file_version,metadata,design_unit
        inquire(unit,pos=position)
        call read_materials(unit,definitions,status)
        if (.not. require_result(ut, ti, check_group, 'Verify library record header', &
            status == 0)) return
        definitions%items(3)%name=''
        write(unit,pos=position)
        call write_materials(unit,definitions,status)
        if (.not. require_result(ut, ti, check_group, 'Stage a missing material', &
            status == 0)) return
        close(unit)
        call open_project_document(loaded,project,error)
        call ut%test(ti)%check(name="A reference to a deleted material rejects the file atomically",group="studio_project_file", &
            res=len(error)>0.and.all(scene_patch_appearance(loaded%scene,3,id)==fields),expected=.true.)
        ti=ti+1

        doc%scene%light%exposure=1.5_rk
        doc%scene%light%intensity=0.25_rk
        doc%scene%light%direction=[0,1,0]
        call ut%test(ti)%check(name="Lighting alone marks the document dirty",group="studio_project_file", &
            res=doc%modified(),expected=.true.)
        ti=ti+1
        call save_project_document(doc,project,error,remember_path=.true.)
        if (setup_failed(ut, ti, check_group, error)) return
        call open_project_document(loaded,project,error)
        if (setup_failed(ut, ti, check_group, error)) return
        call ut%test(ti)%check(name="Project lighting and shared assignments reopen together",group="studio_project_file", &
            res=same_light(doc%scene%light,loaded%scene%light).and..not.loaded%modified().and. &
                all(scene_patch_appearance(loaded%scene,3,id)==fields),expected=.true.)
        ti=ti+1
        open(newunit=unit,file=project,status='old',access='stream',form='unformatted',action='readwrite')
        read(unit) signature,file_version,metadata,design_unit
        call read_materials(unit,definitions,status)
        if (.not. require_result(ut, ti, check_group, 'Verify lighting record header', &
            status == 0)) return
        inquire(unit,pos=position)
        write(unit,pos=position)9.0d0
        close(unit)
        call open_project_document(loaded,project,error)
        call ut%test(ti)%check(name="Out-of-range exposure leaves the open project intact",group="studio_project_file", &
            res=len(error)>0.and.same_light(doc%scene%light,loaded%scene%light),expected=.true.)
        ti=ti+1
        call check_point_light(ut,ti,loaded,project)
        call check_generated_field(ut,ti,loaded,project)
        call check_project_textures(ut,ti,doc,loaded,project)
        doc%scene%light=render_settings()
        binding=0
        call manage_parameter(doc,'create',binding,'Roughness','35','number',unit_mm,changed,error)
        if (setup_failed(ut, ti, check_group, error, changed)) return
        binding=doc%patches%design%persistent_id(binding)
        doc%scene%library%items(1)%bindings(3)=binding
        doc%scene%library%items(1)%value%roughness=35
        call save_project_document(doc,project,error)
        if (setup_failed(ut, ti, check_group, error)) return
        doc%scene%library%items(1)%bindings(3)=huge(binding)
        call save_project_document(doc,project,error)
        call ut%test(ti)%check(name="An unresolved material parameter prevents saving",group="studio_project_file", &
            res=len(error)>0,expected=.true.)
        ti=ti+1
        call open_project_document(loaded,project,error)
        if (setup_failed(ut, ti, check_group, error)) return
        associate(item=>loaded%scene%library%items(1))
            call ut%test(ti)%check(name="A named finish retains its project parameter on reopen",group="studio_project_file", &
                res=item%bindings(3)==binding.and.item%value%roughness==35,expected=.true.)
            ti=ti+1
        end associate
        call check_light_sources(ut,ti,project)
        call check_environment(ut,ti,project)
        call check_material_detail(ut,ti,project)
        call check_scene_optics(ut,ti,project)
    end subroutine run_project_file_tests

    subroutine check_material_detail(ut,ti,project)
        use, intrinsic :: iso_fortran_env, only: int64,dp=>real64
        use forcad_render, only: texture_t => texture, material_t => material
        use forcad_studio_materials, only: material_detail_edit,material_channels,detail_values,set_detail_value,same_library
        use forcad_studio_scene, only: commit_studio_material,commit_studio_texture
        use forcad_studio_project_merge, only: merge_studio_document
        use forcad_studio_edit_history, only: document_undo_stamp,undo_document_edit,redo_document_edit,document_undo_result_t
        use forcad_studio_textures, only: texture_count
        type(unit_tests),intent(inout) :: ut
        integer,intent(inout) :: ti
        character(*),intent(in) :: project
        type(studio_document_t) :: doc,loaded,target
        type(document_undo_result_t) :: undo
        type(material_detail_edit) :: edit
        type(material_t) :: finish
        type(texture_t) :: image
        real(dp) :: values(size(material_channels)-3)
        character(6*integer_units) :: channels
        character(:),allocatable :: error,records
        integer(int64) :: before,revision
        integer :: kind,id,handle,driver,i,unit,bytes,pos
        logical :: changed,ok

        call reset_project_document(doc,.false.)
        doc%model_unit=unit_mm
        call construct_studio_primitive(box_shape,'Mapped solid',[0,0,0]*1.0_rk,[2,3,4]*1.0_rk,kind,id,error,doc%patches)
        if (setup_failed(ut, ti, check_group, error)) return
        call refresh_studio_scene(doc%scene,doc%patches)
        changed=commit_studio_material(doc%scene,kind,[id],catalog=doc%patches,action='create',name='Panel',error=error)
        if (setup_failed(ut, ti, check_group, error, changed)) return
        before=document_undo_stamp(doc)
        revision=doc%patches%patch_revision(kind,id)
        edit%channel=[1,2,3,5,4,5]
        edit%strength=[0.25_dp,0.5_dp,1.0_dp,3.0_dp,0.125_dp,0.75_dp]
        edit%albedo=0
        edit%specular=0.5_dp
        edit%anisotropy=0.25_dp
        edit%clearcoat=0.875_dp
        changed=commit_studio_material(doc%scene,kind,[id],catalog=doc%patches,action='edit',name='Panel',error=error,detail=edit)
        call ut%test(ti)%check(name='Map channels require a project image or field',group='studio_project_file', &
            res=.not.changed.and.len(error)>0.and.document_undo_stamp(doc)==before,expected=.true.)
        ti=ti+1

        allocate(image%pixels(2,2))
        image%pixels=reshape([0,255,65280,16711680],[2,2])
        changed=commit_studio_texture(doc%scene,doc%patches,'Panel',error,image=image)
        if (setup_failed(ut, ti, check_group, error, changed)) return
        call save_project_document(doc,project,error,remember_path=.true.)
        if (setup_failed(ut, ti, check_group, error)) return
        before=document_undo_stamp(doc)
        edit%channel(6)=2
        changed=commit_studio_material(doc%scene,kind,[id],catalog=doc%patches,action='edit',name='Panel',error=error,detail=edit)
        ok=.not.changed.and.len(error)>0
        edit%channel(6)=5
        call set_detail_value(edit,7,101.0_dp)
        changed=commit_studio_material(doc%scene,kind,[id],catalog=doc%patches,action='edit',name='Panel',error=error,detail=edit)
        call ut%test(ti)%check(name='Invalid normal channels and emission scales preserve finish', &
            group='studio_project_file',res=ok.and..not.changed.and.len(error)>0.and.document_undo_stamp(doc)==before.and. &
            .not.doc%modified(),expected=.true.)
        ti=ti+1
        call set_detail_value(edit,7,3.0_dp)
        changed=commit_studio_material(doc%scene,kind,[id],catalog=doc%patches,action='edit',name='Panel',error=error,detail=edit)
        if (setup_failed(ut, ti, check_group, error, changed)) return
        finish=doc%scene%library%items(1)%detail
        call ut%test(ti)%check(name='Six maps share one image and one numeric filter chain',group='studio_project_file', &
            res=all(finish%channel==edit%channel).and.all(finish%strength==edit%strength).and..not.finish%albedo.and. &
            finish%specular==0.5_dp.and.finish%anisotropy==0.25_dp.and.finish%clearcoat==0.875_dp.and. &
            texture_count(doc%scene%textures)==1.and.allocated(doc%scene%textures%items(1)%mips(1)%data).and. &
            doc%modified().and.doc%patches%patch_revision(kind,id)==revision,expected=.true.)
        ti=ti+1
        call undo_document_edit(doc,undo)
        call ut%test(ti)%check(name='Undo frees unused numeric levels and restores a clean document', &
            group='studio_project_file',res=undo%changed.and.document_undo_stamp(doc)==before.and..not.doc%modified().and. &
            .not.allocated(doc%scene%textures%items(1)%mips(1)%data).and.allocated(doc%scene%textures%items(1)%mips(1)%pixels), &
            expected=.true.)
        ti=ti+1
        changed=redo_document_edit(doc,error)
        if (setup_failed(ut, ti, check_group, error, changed)) return
        before=document_undo_stamp(doc)
        changed=commit_studio_material(doc%scene,kind,[id],catalog=doc%patches,action='edit',name='Panel',error=error,detail=edit)
        call ut%test(ti)%check(name='Redo restores all channels and identical edits keep history', &
            group='studio_project_file',res=.not.changed.and.len(error)==0.and.document_undo_stamp(doc)==before.and. &
            doc%scene%library%items(1)%detail%matches(finish).and.allocated(doc%scene%textures%items(1)%mips(1)%data), &
            expected=.true.)
        ti=ti+1

        handle=0
        call manage_parameter(doc,'create',handle,'A','25','number',unit_mm,changed,error)
        if (setup_failed(ut, ti, check_group, error, changed)) return
        driver=doc%patches%design%persistent_id(handle)
        do i=4,12
            changed=commit_studio_material(doc%scene,kind,[id],catalog=doc%patches,action='bind',name='Panel', &
                channel=material_channels(i),parameter=driver,error=error)
            if (setup_failed(ut, ti, check_group, error, changed)) return
        end do
        before=document_undo_stamp(doc)
        call manage_parameter(doc,'set',handle,'','12.5','number',unit_mm,changed,error)
        finish=doc%scene%library%items(1)%detail
        values=detail_values(finish)
        call ut%test(ti)%check(name='One Number drives optics and six map scales without resampling', &
            group='studio_project_file',res=changed.and.all(values(:9)==12.5_dp).and.finish%anisotropy==0.125_dp.and. &
            texture_count(doc%scene%textures)==1.and.doc%patches%patch_revision(kind,id)==revision,expected=.true.)
        ti=ti+1
        call undo_document_edit(doc,undo)
        values=detail_values(doc%scene%library%items(1)%detail)
        ok=undo%changed.and.document_undo_stamp(doc)==before.and.all(values(:9)==25)
        changed=redo_document_edit(doc,error)
        call ut%test(ti)%check(name='Undo and Redo resolve the Number and all driven maps as one edit', &
            group='studio_project_file', &
            res=ok.and.changed.and.doc%scene%library%items(1)%detail%matches(finish),expected=.true.)
        ti=ti+1
        before=document_undo_stamp(doc)
        call manage_parameter(doc,'set',handle,'','101','number',unit_mm,changed,error)
        call ut%test(ti)%check(name='An invalid Number identifies the optical property and rolls back', &
            group='studio_project_file', &
            res=.not.changed.and.index(error,'specular')>0.and.document_undo_stamp(doc)==before.and. &
            doc%scene%library%items(1)%detail%matches(finish),expected=.true.)
        ti=ti+1
        edit=material_detail_edit(clearcoat=0.25_dp)
        edit%strength(6)=0.5_dp
        changed=commit_studio_material(doc%scene,kind,[id],catalog=doc%patches,action='edit',name='Panel',error=error,detail=edit)
        finish%clearcoat=0.25_dp
        finish%strength(6)=0.5_dp
        associate(item=>doc%scene%library%items(1))
            call ut%test(ti)%check(name='Partial literals unlink only clearcoat and normal strength',group='studio_project_file', &
                res=changed.and.item%detail%matches(finish).and.item%bindings(6)==0.and.item%bindings(12)==0.and. &
                count(item%bindings==driver)==7,expected=.true.)
            ti=ti+1
        end associate
        changed=commit_studio_material(doc%scene,kind,[id],catalog=doc%patches,action='create',name='Face',face=2,error=error)
        if (setup_failed(ut, ti, check_group, error, changed)) return
        associate(item=>doc%scene%library%items(2))
            call ut%test(ti)%check(name='Independent face copies keep evaluated maps and reuse the image', &
                group='studio_project_file', &
                res=item%detail%matches(finish).and.all(item%bindings==0).and.item%texture==1,expected=.true.)
            ti=ti+1
        end associate
        call save_project_document(doc,project,error,remember_path=.true.)
        if (setup_failed(ut, ti, check_group, error)) return
        call open_project_document(loaded,project,error)
        if (setup_failed(ut, ti, check_group, error)) return
        open(newunit=unit,file=project,status='old',access='stream',form='unformatted',action='readwrite')
        call ut%test(ti)%check(name='FCAD restores both finishes, bindings and one shared image', &
            group='studio_project_file',res=same_library(loaded%scene%library,doc%scene%library).and. &
            texture_count(loaded%scene%textures)==1.and.allocated(loaded%scene%textures%items(1)%mips(1)%data).and. &
            .not.loaded%modified(),expected=.true.)
        ti=ti+1
        inquire(unit,size=bytes)
        allocate(character(bytes)::records)
        read(unit,pos=1)records
        channels=transfer(finish%channel,channels)
        pos=index(records,channels)
        if (.not. require_result(ut, ti, check_group, 'Verify packed material channels', &
            pos > 0)) return
        write(unit,pos=pos)5
        close(unit)
        call open_project_document(loaded,project,error)
        call ut%test(ti)%check(name='A corrupt roughness selector cannot replace the open project',group='studio_project_file', &
            res=len(error)>0.and.same_library(loaded%scene%library,doc%scene%library),expected=.true.)
        ti=ti+1

        call reset_project_document(target,.false.)
        target%model_unit=unit_cm
        changed=merge_studio_document(target,loaded,error)
        if (setup_failed(ut, ti, check_group, error, changed)) return
        associate(item=>target%scene%library%items(1))
            call ut%test(ti)%check(name='Transfer freezes map and optical links at the same values', &
                group='studio_project_file',res=item%detail%matches(finish).and.all(item%bindings==0).and. &
                texture_count(target%scene%textures)==1.and.allocated(target%scene%textures%items(1)%mips(1)%data),expected=.true.)
            ti=ti+1
        end associate
        call undo_document_edit(target,undo)
        ok=undo%changed.and.material_slots(target%scene%library)==0
        changed=redo_document_edit(target,error)
        if (setup_failed(ut, ti, check_group, error, changed)) return
        call ut%test(ti)%check(name='Transfer Undo and Redo restore maps and numeric filters', &
            group='studio_project_file',res=ok.and.target%scene%library%items(1)%detail%matches(finish).and. &
            allocated(target%scene%textures%items(1)%mips(1)%data),expected=.true.)
        ti=ti+1
        changed=commit_studio_texture(loaded%scene,loaded%patches,'Panel',error,texture=0)
        if (setup_failed(ut, ti, check_group, error, changed)) return
        call save_project_document(loaded,project,error)
        if (setup_failed(ut, ti, check_group, error)) return
        call open_project_document(target,project,error)
        if (setup_failed(ut, ti, check_group, error)) return
        associate(item=>target%scene%library%items(1))
            ok=item%texture==0.and.all(item%detail%channel==0).and.item%detail%albedo.and. &
                all(detail_values(item%detail)==detail_values(finish)).and.count(item%bindings==driver)==7
        end associate
        call undo_document_edit(loaded,undo)
        call ut%test(ti)%check(name='Image removal keeps optics and scales and Undo restores channels', &
            group='studio_project_file',res=ok.and.undo%changed.and.same_library(loaded%scene%library,doc%scene%library), &
            expected=.true.)
        ti=ti+1

        ! Literal expansion of A would exceed 256 characters after transfer.
        changed=commit_studio_texture(loaded%scene,loaded%patches,'Panel',error,field='u*('//repeat('A+',45)//'A)/600')
        if (setup_failed(ut, ti, check_group, error, changed)) return
        call reset_project_document(target,.false.)
        target%model_unit=unit_mm
        changed=merge_studio_document(target,loaded,error)
        if (setup_failed(ut, ti, check_group, error, changed)) return
        call save_project_document(target,project,error)
        if (setup_failed(ut, ti, check_group, error)) return
        call open_project_document(target,project,error)
        if (setup_failed(ut, ti, check_group, error)) return
        associate(item=>target%scene%library%items(1))
            call ut%test(ti)%check(name='Baking a nonportable field keeps the numeric encoding', &
                group='studio_project_file',res=item%encoded_field.and.item%field==''.and.item%detail%matches(finish).and. &
                .not.allocated(target%scene%textures%items(item%texture)%mips(1)%data),expected=.true.)
            ti=ti+1
        end associate
    end subroutine check_material_detail

    subroutine check_scene_optics(ut,ti,project)
        use, intrinsic :: iso_fortran_env, only: int64,dp=>real64,file_storage_size
        use forcad_render, only: material_t => material
        use forcad_studio_core_primitives, only: rectangle_shape
        use forcad_studio_materials, only: material_detail_edit,material_channels,detail_values,set_detail_value,same_library
        use forcad_studio_scene, only: commit_studio_material,copy_studio_material
        use forcad_studio_project_merge, only: merge_studio_document
        use forcad_studio_edit_history, only: document_undo_stamp,undo_document_edit,redo_document_edit,document_undo_result_t
        type(unit_tests),intent(inout) :: ut
        integer,intent(inout) :: ti
        character(*),intent(in) :: project
        type(studio_document_t) :: doc,loaded,target
        type(document_undo_result_t) :: undo
        type(material_detail_edit) :: edit
        type(material_t) :: finish
        real(dp),parameter :: inputs(7)=[12.5_dp,75.0_dp,1.75_dp,250.0_dp,100.0_dp,50.0_dp,25.0_dp]
        real(dp) :: values(size(material_channels)-3)
        integer(int64) :: before
        integer :: kind,id,sheet,i,weight,index_handle,distance,links(7),unit,bytes,pos
        character(7*storage_size(0.0_dp)/file_storage_size) :: optics
        character(:),allocatable :: error,records
        logical :: changed,ok

        call reset_project_document(doc,.false.)
        doc%model_unit=unit_mm
        call construct_studio_primitive(rectangle_shape,'Film',[0,0,0]*1.0_rk,[2,3,0]*1.0_rk,kind,sheet,error,doc%patches)
        if (setup_failed(ut, ti, check_group, error)) return
        call construct_studio_primitive(box_shape,'Block',[0,0,1]*1.0_rk,[2,3,4]*1.0_rk,kind,id,error,doc%patches)
        if (setup_failed(ut, ti, check_group, error)) return
        call refresh_studio_scene(doc%scene,doc%patches)
        changed=commit_studio_material(doc%scene,2,[sheet],catalog=doc%patches,action='create',name='Film', &
            detail=material_detail_edit(specular=0.25_dp),error=error)
        if (setup_failed(ut, ti, check_group, error, changed)) return
        edit%boundary=1
        edit%ray_depth=8
        do i=1,size(inputs)
            call set_detail_value(edit,i+9,inputs(i))
        end do
        changed=commit_studio_material(doc%scene,3,[id],catalog=doc%patches,action='create',name='Crystal',detail=edit,error=error)
        if (setup_failed(ut, ti, check_group, error, changed)) return
        finish=doc%scene%library%items(2)%detail
        values=detail_values(finish)
        call ut%test(ti)%check(name='Weights and tint use percentages, index and distance literals', &
            group='studio_project_file',res=all(values(10:)==inputs).and.finish%transmission==0.75_dp.and. &
            finish%reflection==0.125_dp.and.all(finish%tint==[1.0_dp,0.5_dp,0.25_dp]).and.finish%boundary==1.and. &
            finish%ray_depth==8.and.doc%scene%library%items(2)%value%opacity==255,expected=.true.)
        ti=ti+1

        before=document_undo_stamp(doc)
        changed=commit_studio_material(doc%scene,2,[sheet],catalog=doc%patches,action='assign',name='Crystal',error=error)
        ok=.not.changed.and.index(error,'whole volume')>0
        changed=commit_studio_material(doc%scene,3,[id],catalog=doc%patches,action='assign',name='Film',face=4,error=error)
        call ut%test(ti)%check(name='Closed media reject sheets and open face overrides', &
            group='studio_project_file',res=ok.and..not.changed.and.index(error,'whole volume')>0.and. &
            document_undo_stamp(doc)==before,expected=.true.)
        ti=ti+1
        ok=.true.
        do i=1,5
            edit=material_detail_edit()
            select case(i)
            case(1)
                call set_detail_value(edit,12,0.99_dp)
            case(2)
                call set_detail_value(edit,13,-1.0_dp)
            case(3)
                call set_detail_value(edit,16,101.0_dp)
            case(4)
                edit%ray_depth=9
            case default
                edit%boundary=2
            end select
            changed=commit_studio_material(doc%scene,3,[id],catalog=doc%patches,action='edit',name='Crystal', &
                detail=edit,error=error)
            ok=ok.and..not.changed.and.len(error)>0
        end do
        call ut%test(ti)%check(name='Invalid optics and boundary inputs preserve valid finish', &
            group='studio_project_file',res=ok.and.document_undo_stamp(doc)==before.and. &
            doc%scene%library%items(2)%detail%matches(finish),expected=.true.)
        ti=ti+1

        weight=0
        index_handle=0
        distance=0
        call manage_parameter(doc,'create',weight,'Weight','0','number',unit_mm,changed,error)
        if (setup_failed(ut, ti, check_group, error, changed)) return
        call manage_parameter(doc,'create',index_handle,'IndexRatio','1.5','number',unit_mm,changed,error)
        if (setup_failed(ut, ti, check_group, error, changed)) return
        call manage_parameter(doc,'create',distance,'PathLength','40 mm','length',unit_mm,changed,error)
        if (setup_failed(ut, ti, check_group, error, changed)) return
        links=doc%patches%design%persistent_id(weight)
        links(3)=doc%patches%design%persistent_id(index_handle)
        links(4)=doc%patches%design%persistent_id(distance)
        changed=commit_studio_material(doc%scene,2,[sheet],catalog=doc%patches,action='edit',name='Film', &
            detail=material_detail_edit(boundary=1),error=error)
        if (setup_failed(ut, ti, check_group, error, changed)) return
        changed=commit_studio_material(doc%scene,2,[sheet],catalog=doc%patches,action='bind',name='Film', &
            channel='transmission',parameter=links(1),error=error)
        if (setup_failed(ut, ti, check_group, error, changed)) return
        before=document_undo_stamp(doc)
        call manage_parameter(doc,'set',weight,'','50','number',unit_mm,changed,error)
        call ut%test(ti)%check(name='Linked transmission cannot activate closed media on a sheet', &
            group='studio_project_file',res=.not.changed.and.index(error,'whole volume')>0.and. &
            document_undo_stamp(doc)==before.and.doc%scene%library%items(1)%detail%transmission==0,expected=.true.)
        ti=ti+1
        changed=commit_studio_material(doc%scene,2,[sheet],catalog=doc%patches,action='edit',name='Film', &
            detail=material_detail_edit(boundary=0),error=error)
        if (setup_failed(ut, ti, check_group, error, changed)) return
        call manage_parameter(doc,'set',weight,'','50','number',unit_mm,changed,error)
        if (setup_failed(ut, ti, check_group, error, changed)) return
        changed=commit_studio_material(doc%scene,3,[id],catalog=doc%patches,action='bind',name='Crystal', &
            channel='absorption_distance',parameter=links(1),error=error)
        ok=.not.changed.and.index(error,'Length')>0
        changed=commit_studio_material(doc%scene,3,[id],catalog=doc%patches,action='bind',name='Crystal', &
            channel='ior',parameter=links(4),error=error)
        call ut%test(ti)%check(name='Only the absorption distance accepts a Length link',group='studio_project_file', &
            res=ok.and..not.changed.and.index(error,'Number')>0,expected=.true.)
        ti=ti+1
        do i=1,size(links)
            changed=commit_studio_material(doc%scene,3,[id],catalog=doc%patches,action='bind',name='Crystal', &
                channel=material_channels(i+12),parameter=links(i),error=error)
            if (setup_failed(ut, ti, check_group, error, changed)) return
        end do
        before=document_undo_stamp(doc)
        call manage_parameter(doc,'set',index_handle,'','5','number',unit_mm,changed,error)
        ok=.not.changed.and.index(error,'ior')>0
        call manage_parameter(doc,'set',distance,'','-1 mm','length',unit_mm,changed,error)
        call ut%test(ti)%check(name='Invalid linked distances and indices roll back both parameters',group='studio_project_file', &
            res=ok.and..not.changed.and.index(error,'absorption_distance')>0.and.document_undo_stamp(doc)==before,expected=.true.)
        ti=ti+1
        call manage_parameter(doc,'set',weight,'','25','number',unit_mm,changed,error)
        if (setup_failed(ut, ti, check_group, error, changed)) return
        finish=doc%scene%library%items(2)%detail
        values=detail_values(finish)
        call undo_document_edit(doc,undo)
        ok=undo%changed.and.doc%scene%library%items(2)%detail%reflection==0.5_dp
        changed=redo_document_edit(doc,error)
        call ut%test(ti)%check(name='Undo and Redo restore seven optical links and the sheet driver', &
            group='studio_project_file',res=ok.and.changed.and.doc%scene%library%items(2)%detail%matches(finish).and. &
            all(values(10:)==[25.0_dp,25.0_dp,1.5_dp,40.0_dp,25.0_dp,25.0_dp,25.0_dp]).and. &
            doc%scene%library%items(1)%detail%transmission==0.25_dp,expected=.true.)
        ti=ti+1
        changed=doc%change_units(unit_cm,unit_cm,error)
        ok=changed.and.abs(doc%scene%library%items(2)%detail%absorption_distance-4)<1e-10_dp
        call undo_document_edit(doc,undo)
        call ut%test(ti)%check(name='Unit changes and Undo recompute the linked physical distance', &
            group='studio_project_file',res=ok.and.undo%changed.and.doc%scene%library%items(2)%detail%matches(finish), &
            expected=.true.)
        ti=ti+1
        edit=material_detail_edit(ray_depth=3)
        edit%tint(2)=0.875_dp
        changed=commit_studio_material(doc%scene,3,[id],catalog=doc%patches,action='edit',name='Crystal',detail=edit,error=error)
        links(6)=0
        finish%tint(2)=0.875_dp
        finish%ray_depth=3
        associate(item=>doc%scene%library%items(2))
            call ut%test(ti)%check(name='Literal green tint and depth edits replace only the green link', &
                group='studio_project_file',res=changed.and.all(item%bindings(13:19)==links).and.item%detail%matches(finish), &
                expected=.true.)
            ti=ti+1
        end associate

        call save_project_document(doc,project,error,remember_path=.true.)
        if (setup_failed(ut, ti, check_group, error)) return
        call open_project_document(loaded,project,error)
        if (setup_failed(ut, ti, check_group, error)) return
        open(newunit=unit,file=project,status='old',access='stream',form='unformatted',action='readwrite')
        call ut%test(ti)%check(name='FCAD restores both media, links and untextured ray settings', &
            group='studio_project_file',res=same_library(loaded%scene%library,doc%scene%library).and. &
            .not.loaded%modified(),expected=.true.)
        ti=ti+1
        inquire(unit,size=bytes)
        allocate(character(bytes)::records)
        read(unit,pos=1)records
        optics=transfer([finish%reflection,finish%transmission,finish%ior,finish%absorption_distance,finish%tint],optics)
        pos=index(records,optics)
        if (.not. require_result(ut, ti, check_group, 'Verify packed optical properties', &
            pos > 0)) return
        write(unit,pos=pos+len(optics))2
        close(unit)
        call open_project_document(loaded,project,error)
        call ut%test(ti)%check(name='An unknown boundary cannot replace a valid project',group='studio_project_file', &
            res=len(error)>0.and.same_library(loaded%scene%library,doc%scene%library),expected=.true.)
        ti=ti+1

        call reset_project_document(target,.false.)
        target%model_unit=unit_cm
        changed=merge_studio_document(target,loaded,error)
        if (setup_failed(ut, ti, check_group, error, changed)) return
        finish%absorption_distance=4
        associate(item=>target%scene%library%items(2))
            call ut%test(ti)%check(name='Transfer freezes optics and converts only absorption length', &
                group='studio_project_file',res=all(item%bindings==0).and.item%detail%matches(finish),expected=.true.)
            ti=ti+1
        end associate
        call undo_document_edit(target,undo)
        ok=undo%changed.and.material_slots(target%scene%library)==0
        changed=redo_document_edit(target,error)
        if (setup_failed(ut, ti, check_group, error, changed)) return
        call ut%test(ti)%check(name='Transfer Undo and Redo preserve converted optical settings',group='studio_project_file', &
            res=ok.and.target%scene%library%items(2)%detail%matches(finish),expected=.true.)
        ti=ti+1
        call copy_studio_material(doc%scene,3,id,sheet,section_face=2)
        associate(entry=>doc%scene%catalog(2)%entries(sheet))
            call ut%test(ti)%check(name='Extracted surface retains closed medium base color locally', &
                group='studio_project_file',res=entry%material_id==0.and.all(entry%rgb==doc%scene%library%items(2)%value%rgb), &
                expected=.true.)
            ti=ti+1
        end associate
    end subroutine check_scene_optics

    subroutine check_environment(ut,ti,project)
        use, intrinsic :: iso_fortran_env, only: int8,int64,real32
        use, intrinsic :: iso_c_binding, only: c_int
        use forcad_studio_platform_files, only: current_directory,remove_child
        use forcad_studio_lights, only: environment_definition,same_lights,uses_environment,light_definition
        use forcad_studio_document, only: edit_environment,edit_light_source
        use forcad_studio_project_merge, only: merge_studio_document
        use forcad_studio_edit_history, only: document_undo_stamp,undo_document_edit,redo_document_edit,document_undo_result_t
        type(unit_tests),intent(inout) :: ut
        integer,intent(inout) :: ti
        character(*),intent(in) :: project
        type(studio_document_t) :: doc,loaded,target
        type(document_undo_result_t) :: undo
        type(environment_definition) :: sky
        type(light_definition) :: lamp
        integer(int64) :: before,revision
        integer :: driver,rank,id,unit,bytes,pos
        character(:),allocatable :: error,path,records
        character(24) :: samples
        logical :: changed

        call reset_project_document(doc,.false.)
        doc%model_unit=unit_mm
        call construct_studio_primitive(box_shape,'Subject',[0.0_rk,0.0_rk,0.0_rk], &
            [2.0_rk,3.0_rk,4.0_rk],rank,id,error,doc%patches)
        if (setup_failed(ut, ti, check_group, error)) return
        driver=0
        call manage_parameter(doc,'create',driver,'Span','25 mm','length',unit_mm,changed,error)
        if (setup_failed(ut, ti, check_group, error, changed)) return
        before=document_undo_stamp(doc)
        sky%value%enabled=.true.
        sky%value%background=.true.
        sky%value%specular=.true.
        sky%value%sun=.true.
        sky%value%external_sun=.true.
        sky%value%zenith=[1,2,3]
        sky%expression(13)='pi / 12 * 1 rad'
        sky%expression(15)='Span / (5 mm)'
        changed=edit_environment(doc,sky,error,validate_only=.true.)
        call ut%test(ti)%check(name='Sky validation leaves a new project without an environment',group='studio_project_file', &
            res=changed.and..not.uses_environment(doc%scene%lights).and.document_undo_stamp(doc)==before,expected=.true.)
        ti=ti+1
        changed=edit_environment(doc,sky,error)
        if (setup_failed(ut, ti, check_group, error, changed)) return
        associate(v=>doc%scene%lights%environment%value)
            call ut%test(ti)%check(name='Sky expressions resolve angle and dimensionless quantities',group='studio_project_file', &
                res=abs(v%solar_diameter/radians_per_degree-15)<1e-10_rk.and.abs(v%intensity-5)<1e-10_rk,expected=.true.)
            ti=ti+1
        end associate
        before=document_undo_stamp(doc)
        sky%expression(16)='Span'
        changed=edit_environment(doc,sky,error)
        call ut%test(ti)%check(name='A length cannot drive sky rotation',group='studio_project_file', &
            res=.not.changed.and.index(error,'rotation')>0.and.document_undo_stamp(doc)==before,expected=.true.)
        ti=ti+1
        call manage_parameter(doc,'rename',driver,'Extent','','',unit_mm,changed,error)
        call ut%test(ti)%check(name='Parameter rename updates sky references',group='studio_project_file', &
            res=changed.and.doc%scene%lights%environment%expression(15)=='Extent / (5 mm)',expected=.true.)
        ti=ti+1
        before=document_undo_stamp(doc)
        call manage_parameter(doc,'set',driver,'','30 mm','length',unit_mm,changed,error)
        if (setup_failed(ut, ti, check_group, error, changed)) return
        changed=abs(doc%scene%lights%environment%value%intensity-6)<1e-10_rk
        call undo_document_edit(doc,undo)
        call ut%test(ti)%check(name='One Undo restores the parameter and sky intensity',group='studio_project_file', &
            res=changed.and.undo%changed.and.document_undo_stamp(doc)==before.and. &
            abs(doc%scene%lights%environment%value%intensity-5)<1e-10_rk,expected=.true.)
        ti=ti+1
        path=project//'.hdr'
        open(newunit=unit,file=path,status='replace',form='unformatted',access='stream')
        write(unit)'#?RADIANCE',new_line(' '),'# private marker',new_line(' '),'FORMAT=32-bit_rle_rgbe', &
            new_line(' '),new_line(' '),'-Y 1 +X 2',new_line(' '),int([96,64,32,-125,32,64,96,-124],int8)
        close(unit)
        sky=doc%scene%lights%environment
        changed=edit_environment(doc,sky,error,path=path)
        if (setup_failed(ut, ti, check_group, error, changed)) return
        if (.not. require_result(ut, ti, check_group, 'Remove the test panorama', &
            remove_child(current_directory,path,0_c_int) == 0)) return
        associate(image=>doc%scene%radiance)
            revision=image%revision
            call ut%test(ti)%check(name='Panorama samples retain values above display white',group='studio_project_file', &
                res=image%id>0.and.image%id==doc%scene%lights%environment%image.and.maxval(image%pixels)>1,expected=.true.)
            ti=ti+1
        end associate
        sky=doc%scene%lights%environment
        sky%value%azimuth=37*radians_per_degree
        changed=edit_environment(doc,sky,error)
        if (setup_failed(ut, ti, check_group, error, changed)) return
        lamp%name='Panel'
        changed=edit_light_source(doc,0,lamp,.false.,error)
        call ut%test(ti)%check(name='Rotation and new lights reuse the panorama',group='studio_project_file', &
            res=changed.and.revision==doc%scene%radiance%revision.and. &
            doc%scene%lights%environment%value%azimuth==37*radians_per_degree, &
            expected=.true.)
        ti=ti+1
        before=document_undo_stamp(doc)
        changed=edit_environment(doc,sky,error,path=path)
        call ut%test(ti)%check(name='Failed import leaves the panorama and Undo history intact',group='studio_project_file', &
            res=.not.changed.and.len(error)>0.and.document_undo_stamp(doc)==before.and.revision==doc%scene%radiance%revision, &
            expected=.true.)
        ti=ti+1
        call save_project_document(doc,project,error,remember_path=.true.)
        if (setup_failed(ut, ti, check_group, error)) return
        call open_project_document(loaded,project,error)
        if (setup_failed(ut, ti, check_group, error)) return
        open(newunit=unit,file=project,status='old',access='stream',form='unformatted',action='readwrite')
        inquire(unit,size=bytes)
        allocate(character(bytes)::records)
        read(unit,pos=1)records
        samples=transfer(doc%scene%radiance%pixels,samples)
        pos=index(records,samples)
        if (.not. require_result(ut, ti, check_group, 'Verify embedded linear panorama samples', &
            pos > 0)) return
        call ut%test(ti)%check(name='FCAD embeds one panorama without its path or metadata',group='studio_project_file', &
            res=index(records,path)==0.and.index(records,'private marker')==0.and. &
            index(records,samples,back=.true.)==pos,expected=.true.)
        ti=ti+1
        call ut%test(ti)%check(name='Reopening restores the environment without the source file',group='studio_project_file', &
            res=same_lights(loaded%scene%lights,doc%scene%lights).and..not.loaded%modified().and. &
            all(loaded%scene%radiance%pixels==doc%scene%radiance%pixels),expected=.true.)
        ti=ti+1
        write(unit,pos=pos)-1.0_real32
        close(unit)
        revision=loaded%scene%radiance%revision
        call open_project_document(loaded,project,error)
        call ut%test(ti)%check(name='Negative HDR samples cannot replace the active scene',group='studio_project_file', &
            res=len(error)>0.and.revision==loaded%scene%radiance%revision,expected=.true.)
        ti=ti+1
        changed=edit_environment(loaded,sky,error,remove_image=.true.)
        if (.not. require_result(ut, ti, check_group, 'Panorama pixels are released', &
            changed .and. .not. allocated(loaded%scene%radiance%pixels))) return
        call undo_document_edit(loaded,undo)
        call ut%test(ti)%check(name='Undo restores a removed panorama and saved state',group='studio_project_file', &
            res=undo%changed.and..not.loaded%modified().and. &
            all(loaded%scene%radiance%pixels==doc%scene%radiance%pixels),expected=.true.)
        ti=ti+1
        call reset_project_document(target,.false.)
        changed=merge_studio_document(target,loaded,error)
        if (setup_failed(ut, ti, check_group, error, changed)) return
        call ut%test(ti)%check(name='Project import transfers evaluated sky and linear pixels',group='studio_project_file', &
            res=all(target%scene%lights%environment%expression=='').and. &
            all(target%scene%radiance%pixels==doc%scene%radiance%pixels),expected=.true.)
        ti=ti+1
        call undo_document_edit(target,undo)
        if (.not. require_result(ut, ti, check_group, 'Verify environment Undo', &
            undo%changed .and. .not. uses_environment(target%scene%lights))) return
        changed=redo_document_edit(target,error)
        call ut%test(ti)%check(name='One Redo restores imported geometry and panorama',group='studio_project_file', &
            res=changed.and.all(target%scene%radiance%pixels==doc%scene%radiance%pixels),expected=.true.)
        ti=ti+1
        revision=target%scene%radiance%revision
        changed=merge_studio_document(target,loaded,error)
        call ut%test(ti)%check(name='Import preserves an existing destination environment',group='studio_project_file', &
            res=changed.and.revision==target%scene%radiance%revision,expected=.true.)
        ti=ti+1
    end subroutine check_environment

    subroutine check_light_sources(ut,ti,project)
        use, intrinsic :: iso_fortran_env, only: int64
        use forcad_core, only: frame_t => frame
        use forcad_render, only: light_rectangle, light_spot, light_t => light
        use forcad_studio_lights, only: light_definition,light_count,light_id,same_lights,world_light
        use forcad_studio_document, only: edit_light_source
        use forcad_studio_edit_history, only: document_undo_stamp,undo_document_edit,redo_document_edit,document_undo_result_t
        use forcad_studio_coordinate_frames, only: frame_collection
        use forcad_studio_project_merge, only: merge_studio_document
        type(unit_tests),intent(inout) :: ut
        integer,intent(inout) :: ti
        character(*),intent(in) :: project
        type(studio_document_t) :: doc,loaded,target
        type(frame_collection) :: frames
        type(frame_t) :: placement
        type(light_definition) :: item
        type(light_t) :: source
        type(document_undo_result_t) :: undo
        character(:),allocatable :: error
        integer(int64) :: before
        logical :: changed
        integer :: driver,rank,id

        call reset_project_document(doc,.false.)
        doc%model_unit=unit_mm
        call construct_studio_primitive(box_shape,'Subject',[0.0_rk,0.0_rk,0.0_rk], &
            [2.0_rk,3.0_rk,4.0_rk],rank,id,error,doc%patches)
        if (setup_failed(ut, ti, check_group, error)) return
        placement%origin=[10,20,30]
        if (.not. require_result(ut, ti, check_group, 'Verify a named light frame', &
            frames%append('Rig',placement))) return
        changed=doc%commit_frames(frames,'Rig',error)
        if (setup_failed(ut, ti, check_group, error, changed)) return
        driver=0
        call manage_parameter(doc,'create',driver,'Span','25 mm','length',unit_mm,changed,error)
        if (setup_failed(ut, ti, check_group, error, changed)) return
        item%name='Panel'
        item%value%kind=light_rectangle
        item%value%position=[1,2,3]
        item%frame=1
        item%expression(17)='Span + Span'
        before=document_undo_stamp(doc)
        changed=edit_light_source(doc,0,item,.false.,error,validate_only=.true.)
        call ut%test(ti)%check(name='Light validation does not insert a source or record an edit',group='studio_project_file', &
            res=changed.and.light_count(doc%scene%lights)==0.and.document_undo_stamp(doc)==before,expected=.true.)
        ti=ti+1
        changed=edit_light_source(doc,0,item,.false.,error)
        if (setup_failed(ut, ti, check_group, error, changed)) return
        source=world_light(doc%scene%lights%items(1),doc%frames)
        call ut%test(ti)%check(name='Area light resolves local position and two length references',group='studio_project_file', &
            res=all(source%position==[11,22,33]).and.source%width==50,expected=.true.)
        ti=ti+1
        frames%entries(1)%placement%origin(3)=35
        changed=doc%commit_frames(frames,'Move rig',error)
        source=world_light(doc%scene%lights%items(1),doc%frames)
        call ut%test(ti)%check(name='Moving a named frame moves its emitter',group='studio_project_file', &
            res=changed.and.source%position(3)==38,expected=.true.)
        ti=ti+1
        before=document_undo_stamp(doc)
        call manage_parameter(doc,'set',driver,'','0 mm','length',unit_mm,changed,error)
        call ut%test(ti)%check(name='Zero width rolls back both the parameter and source',group='studio_project_file', &
            res=.not.changed.and.len(error)>0.and.document_undo_stamp(doc)==before.and.doc%scene%lights%items(1)%value%width==50, &
            expected=.true.)
        ti=ti+1
        call manage_parameter(doc,'delete',driver,'','','',unit_mm,changed,error)
        call ut%test(ti)%check(name='A light prevents deletion of a linked parameter',group='studio_project_file', &
            res=.not.changed.and.len(error)>0.and.doc%patches%design%model%id('Span')==driver,expected=.true.)
        ti=ti+1
        call manage_parameter(doc,'rename',driver,'Extent','','',unit_mm,changed,error)
        call ut%test(ti)%check(name='A rename updates every bound token',group='studio_project_file', &
            res=changed.and.doc%scene%lights%items(1)%expression(17)=='Extent + Extent',expected=.true.)
        ti=ti+1
        before=document_undo_stamp(doc)
        call manage_parameter(doc,'set',driver,'','30 mm','length',unit_mm,changed,error)
        if (setup_failed(ut, ti, check_group, error, changed)) return
        call undo_document_edit(doc,undo)
        call ut%test(ti)%check(name='One Undo restores the driving dimension and source',group='studio_project_file', &
            res=undo%changed.and.document_undo_stamp(doc)==before.and.doc%scene%lights%items(1)%value%width==50,expected=.true.)
        ti=ti+1
        changed=redo_document_edit(doc,error)
        call ut%test(ti)%check(name='Redo restores the evaluated width',group='studio_project_file', &
            res=changed.and.doc%scene%lights%items(1)%value%width==60,expected=.true.)
        ti=ti+1
        changed=doc%change_units(unit_cm,unit_cm,error)
        call ut%test(ti)%check(name='Linked light lengths follow the project unit',group='studio_project_file', &
            res=changed.and.abs(doc%scene%lights%items(1)%value%width-6)<1e-10_rk,expected=.true.)
        ti=ti+1
        call undo_document_edit(doc,undo)
        item=light_definition()
        item%name='Spot'
        item%value%kind=light_spot
        item%frame=-1
        item%expression(15)='Extent'
        before=document_undo_stamp(doc)
        changed=edit_light_source(doc,0,item,.false.,error)
        call ut%test(ti)%check(name='A spot angle rejects a length before committing',group='studio_project_file', &
            res=.not.changed.and.len(error)>0.and.document_undo_stamp(doc)==before,expected=.true.)
        ti=ti+1
        item%expression(15)='pi / 12 * 1 rad'
        item%value%temperature=4200
        changed=edit_light_source(doc,0,item,.false.,error)
        if (setup_failed(ut, ti, check_group, error, changed)) return
        call save_project_document(doc,project,error,remember_path=.true.)
        if (setup_failed(ut, ti, check_group, error)) return
        call open_project_document(loaded,project,error)
        if (setup_failed(ut, ti, check_group, error)) return
        call ut%test(ti)%check(name='Save As restores named and camera lights, units and formulas',group='studio_project_file', &
            res=same_lights(loaded%scene%lights,doc%scene%lights).and..not.loaded%modified().and. &
            abs(loaded%scene%lights%items(2)%value%inner_angle/radians_per_degree-15)<1e-10_rk.and. &
            loaded%scene%lights%items(2)%value%camera,expected=.true.)
        ti=ti+1
        call ut%test(ti)%check(name='Ordinary lights load without shadows',group='studio_project_file', &
            res=.not.loaded%scene%lights%items(1)%value%shadows,expected=.true.)
        ti=ti+1
        item=doc%scene%lights%items(1)
        item%value%shadows=.true.
        item%value%samples=13
        item%value%casters=3
        item%value%receivers=5
        item%expression(20)='Extent / 100'
        before=document_undo_stamp(doc)
        changed=edit_light_source(doc,1,item,.false.,error)
        if (setup_failed(ut, ti, check_group, error, changed)) return
        call undo_document_edit(doc,undo)
        call ut%test(ti)%check(name='Undo restores all shadow options together',group='studio_project_file', &
            res=undo%changed.and.document_undo_stamp(doc)==before.and.same_lights(doc%scene%lights,loaded%scene%lights), &
            expected=.true.)
        ti=ti+1
        changed=redo_document_edit(doc,error)
        if (setup_failed(ut, ti, check_group, error, changed)) return
        call save_project_document(doc,project,error,remember_path=.true.)
        if (setup_failed(ut, ti, check_group, error)) return
        call open_project_document(loaded,project,error)
        if (setup_failed(ut, ti, check_group, error)) return
        associate(v=>loaded%scene%lights%items(1)%value)
            call ut%test(ti)%check(name='FCAD round trips shadow masks, budget and linked tolerance', &
                group='studio_project_file', &
                res=same_lights(loaded%scene%lights,doc%scene%lights).and.v%shadows.and.v%samples==13.and. &
                v%casters==3.and.v%receivers==5.and.abs(v%tolerance-0.3_rk)<1e-10_rk.and. &
                loaded%scene%lights%items(1)%expression(20)=='Extent / 100',expected=.true.)
            ti=ti+1
        end associate
        changed=edit_light_source(loaded,1,item,.true.,error)
        call ut%test(ti)%check(name='Removing a source preserves other source IDs',group='studio_project_file', &
            res=changed.and.light_id(loaded%scene%lights,'Spot')==2.and.loaded%modified(),expected=.true.)
        ti=ti+1
        call undo_document_edit(loaded,undo)
        call ut%test(ti)%check(name='Undo restores saved lighting without a dirty project',group='studio_project_file', &
            res=undo%changed.and..not.loaded%modified(),expected=.true.)
        ti=ti+1
        call reset_project_document(target,.false.)
        target%model_unit=unit_cm
        changed=merge_studio_document(target,loaded,error)
        if (setup_failed(ut, ti, check_group, error, changed)) return
        if (.not. require_result(ut, ti, check_group, 'Verify both project lights after Undo and import', &
            light_count(target%scene%lights) == 2)) return
        associate(panel=>target%scene%lights%items(1))
            call ut%test(ti)%check(name='Project import scales the tolerance and preserves masks',group='studio_project_file', &
                res=panel%value%shadows.and.panel%value%casters==3.and.panel%value%receivers==5.and. &
                abs(panel%value%tolerance-0.03_rk)<1e-10_rk,expected=.true.)
            ti=ti+1
            call ut%test(ti)%check(name='Project import resolves foreign frames and scales lights',group='studio_project_file', &
                res=panel%frame==0.and.all(panel%expression=='').and.abs(panel%value%width-6)<1e-10_rk.and. &
                abs(panel%value%position(3)-3.8_rk)<1e-10_rk.and.target%scene%lights%items(2)%value%camera,expected=.true.)
            ti=ti+1
        end associate
        call undo_document_edit(target,undo)
        call ut%test(ti)%check(name='One Undo removes imported geometry and both sources',group='studio_project_file', &
            res=undo%changed.and.light_count(target%scene%lights)==0,expected=.true.)
        ti=ti+1
        changed=redo_document_edit(target,error)
        call ut%test(ti)%check(name='One Redo restores both imported sources',group='studio_project_file', &
            res=changed.and.light_count(target%scene%lights)==2,expected=.true.)
        ti=ti+1
    end subroutine check_light_sources

    subroutine check_point_light(ut,ti,doc,project)
        use forcad_studio_textures, only: texture_count
        use forcad_studio_materials, only: read_light
        use forcad_render, only: transfer_linear
        use forcad_studio_scene, only: commit_studio_light,undo_studio_material,redo_studio_material,studio_material_replay
        type(unit_tests),intent(inout) :: ut
        integer,intent(inout) :: ti
        type(studio_document_t),intent(inout) :: doc
        character(*),intent(in) :: project
        type(studio_document_t) :: loaded
        type(studio_material_replay) :: restore
        type(render_settings) :: original,point,header,display
        type(material_library) :: definitions
        character(:),allocatable :: error
        character(len('ForCAD Studio project')) :: signature
        integer :: unit,version,metadata(14),design_unit,status,position
        logical :: changed

        original=doc%scene%light
        point=original
        point%point=.true.
        point%position=[4,-2,7]
        point%range=12.5_rk
        changed=commit_studio_light(doc%scene,doc%patches,point,error)
        if (setup_failed(ut, ti, check_group, error, changed)) return
        call save_project_document(doc,project,error)
        if (setup_failed(ut, ti, check_group, error)) return
        call open_project_document(loaded,project,error)
        if (setup_failed(ut, ti, check_group, error)) return
        open(newunit=unit,file=project,status='old',access='stream',form='unformatted',action='readwrite')
        read(unit) signature,version,metadata,design_unit
        call read_materials(unit,definitions,status)
        if (.not. require_result(ut, ti, check_group, 'Verify material definitions before the point light', &
            status == 0)) return
        inquire(unit,pos=position)
        call read_light(unit,header,status)
        if (.not. require_result(ut, ti, check_group, 'Verify the common lighting header', &
            status == 0)) return
        position=position+5*real_units
        ! Keep all ordinary lighting values valid and corrupt only the point flag.
        write(unit,pos=position)2
        close(unit)
        call ut%test(ti)%check(name='A point light needs no images',group='studio_project_file', &
            res=same_light(point,loaded%scene%light).and.texture_count(loaded%scene%textures)==0,expected=.true.)
        ti=ti+1
        call open_project_document(loaded,project,error)
        call ut%test(ti)%check(name='An invalid point flag cannot replace the active lighting',group='studio_project_file', &
            res=index(error,'lighting')>0.and.same_light(point,loaded%scene%light),expected=.true.)
        ti=ti+1
        call undo_studio_material(doc%scene,doc%patches,restore)
        call ut%test(ti)%check(name='One Undo returns to directional lighting',group='studio_project_file', &
            res=same_light(doc%scene%light,original),expected=.true.)
        ti=ti+1
        changed=redo_studio_material(doc%scene,restore,doc%patches)
        call ut%test(ti)%check(name='Redo restores point mode, position and range together',group='studio_project_file', &
            res=changed.and.same_light(doc%scene%light,point),expected=.true.)
        ti=ti+1

        display=point
        display%hdr=.true.
        display%transfer=transfer_linear
        display%compression=0.25_rk
        display%white_balance=[1.0_rk,0.75_rk,1.25_rk]
        changed=commit_studio_light(doc%scene,doc%patches,display,error)
        if (setup_failed(ut, ti, check_group, error, changed)) return
        call save_project_document(doc,project,error)
        if (setup_failed(ut, ti, check_group, error)) return
        call open_project_document(loaded,project,error)
        if (setup_failed(ut, ti, check_group, error)) return
        open(newunit=unit,file=project,status='old',access='stream',form='unformatted',action='readwrite')
        read(unit) signature,version,metadata,design_unit
        call read_materials(unit,definitions,status)
        if (.not. require_result(ut, ti, check_group, 'Verify material definitions before HDR lighting', &
            status == 0)) return
        inquire(unit,pos=position)
        call read_light(unit,header,status)
        if (.not. require_result(ut, ti, check_group, 'Verify point lighting before HDR output', &
            status == 0)) return
        position=position+9*real_units+integer_units
        write(unit,pos=position)2
        close(unit)
        call ut%test(ti)%check(name='HDR restores all output controls',group='studio_project_file', &
            res=same_light(display,loaded%scene%light).and..not.loaded%modified(),expected=.true.)
        ti=ti+1
        call open_project_document(loaded,project,error)
        call ut%test(ti)%check(name='A corrupt HDR flag leaves the open project intact',group='studio_project_file', &
            res=index(error,'lighting')>0.and.same_light(display,loaded%scene%light),expected=.true.)
        ti=ti+1
        call undo_studio_material(doc%scene,doc%patches,restore)
        changed=same_light(doc%scene%light,point)
        if(changed)changed=redo_studio_material(doc%scene,restore,doc%patches)
        call ut%test(ti)%check(name='One Undo and Redo restore the complete HDR lighting record',group='studio_project_file', &
            res=changed.and.same_light(doc%scene%light,display),expected=.true.)
        ti=ti+1
        doc%scene%light%hdr=.false.
        call save_project_document(doc,project,error)
        if (setup_failed(ut, ti, check_group, error)) return
        call open_project_document(loaded,project,error)
        call ut%test(ti)%check(name='Switching to CAD retains inactive HDR values on reopen',group='studio_project_file', &
            res=len(error)==0.and.same_light(doc%scene%light,loaded%scene%light),expected=.true.)
        ti=ti+1
        call undo_studio_material(doc%scene,doc%patches)
        call undo_studio_material(doc%scene,doc%patches)
    end subroutine check_point_light

    subroutine check_generated_field(ut,ti,doc,project)
        use, intrinsic :: iso_fortran_env, only: int64
        use forcad_render, only: texture_mapping_t => texture_mapping, projection_cylindrical
        use forcad_studio_textures, only: texture_count
        use forcad_studio_materials, only: same_mapping
        use forcad_studio_project_merge, only: merge_studio_document
        use forcad_studio_scene, only: commit_studio_texture,undo_studio_material,redo_studio_material,studio_material_replay, &
            studio_material_undo_stamp
        type(unit_tests),intent(inout) :: ut
        integer,intent(inout) :: ti
        type(studio_document_t),intent(inout) :: doc
        character(*),intent(in) :: project
        type(studio_document_t) :: loaded,target
        type(studio_material_replay) :: restore
        type(texture_mapping_t) :: mapping
        character(:),allocatable :: error
        integer(int64) :: before,after
        logical :: changed,ok

        mapping%projection=projection_cylindrical
        mapping%origin=[4,5,6]
        mapping%scale=[0.25_rk,3.0_rk]
        changed=commit_studio_texture(doc%scene,doc%patches,'Panel',error,mapping=mapping,field='u')
        if (setup_failed(ut, ti, check_group, error, changed)) return
        associate(tile=>doc%scene%textures%items(1)%pixels)
            call ut%test(ti)%check(name='A field creates one mapped image with a horizontal gradient',group='studio_project_file', &
                res=texture_count(doc%scene%textures)==1.and.all(shape(tile)==[256,256]).and.tile(1,1)<tile(256,1).and. &
                all(tile(:,1)==tile(:,256)).and.same_mapping(mapping,doc%scene%library%items(1)%mapping),expected=.true.)
            ti=ti+1
        end associate
        call save_project_document(doc,project,error,remember_path=.true.)
        if (setup_failed(ut, ti, check_group, error)) return
        before=studio_material_undo_stamp(doc%scene,doc%patches)
        changed=commit_studio_texture(doc%scene,doc%patches,'Panel',error,field='u')
        call ut%test(ti)%check(name='Unchanged field preserves saved project and Undo history', &
            group='studio_project_file',res=.not.changed.and.len(error)==0.and..not.doc%modified().and. &
            studio_material_undo_stamp(doc%scene,doc%patches)==before,expected=.true.)
        ti=ti+1
        changed=commit_studio_texture(doc%scene,doc%patches,'Panel',error,field='u+v')
        call ut%test(ti)%check(name='An invalid sample cannot replace the formula, image or history',group='studio_project_file', &
            res=.not.changed.and.len(error)>0.and..not.doc%modified().and.texture_count(doc%scene%textures)==1.and. &
            studio_material_undo_stamp(doc%scene,doc%patches)==before,expected=.true.)
        ti=ti+1
        changed=commit_studio_texture(doc%scene,doc%patches,'Panel',error,field='u+0')
        after=studio_material_undo_stamp(doc%scene,doc%patches)
        call ut%test(ti)%check(name='New formula with equal pixels reuses the image in one edit', &
            group='studio_project_file',res=changed.and.after>before.and.doc%modified().and. &
            doc%scene%library%items(1)%field=='u+0'.and.texture_count(doc%scene%textures)==1,expected=.true.)
        ti=ti+1
        call undo_studio_material(doc%scene,doc%patches,restore)
        call ut%test(ti)%check(name='One Undo restores the previous expression on the same image',group='studio_project_file', &
            res=doc%scene%library%items(1)%field=='u'.and..not.doc%modified().and. &
            studio_material_undo_stamp(doc%scene,doc%patches)==before,expected=.true.)
        ti=ti+1
        changed=redo_studio_material(doc%scene,restore,doc%patches)
        call ut%test(ti)%check(name='Redo restores the field source and keeps its mapping',group='studio_project_file', &
            res=changed.and.doc%scene%library%items(1)%field=='u+0'.and.same_mapping(mapping, &
            doc%scene%library%items(1)%mapping).and. &
            studio_material_undo_stamp(doc%scene,doc%patches)==after,expected=.true.)
        ti=ti+1

        call save_project_document(doc,project,error)
        if (setup_failed(ut, ti, check_group, error)) return
        call open_project_document(loaded,project,error)
        if (setup_failed(ut, ti, check_group, error)) return
        associate(item=>loaded%scene%library%items(1))
            ok=item%field=='u+0'.and.same_mapping(item%mapping,mapping).and.item%texture==1
            if(ok)ok=all(loaded%scene%textures%items(1)%pixels==doc%scene%textures%items(1)%pixels)
            call ut%test(ti)%check(name='FCAD embeds the field source, pixels and placement together', &
                group='studio_project_file',res=ok.and..not.loaded%modified(),expected=.true.)
            ti=ti+1
        end associate
        call reset_project_document(target,.false.)
        target%model_unit=unit_mm
        changed=merge_studio_document(target,loaded,error)
        if (setup_failed(ut, ti, check_group, error, changed)) return
        associate(item=>target%scene%library%items(1))
            call ut%test(ti)%check(name='Import preserves the field and scales physical tile lengths', &
                group='studio_project_file',res=item%field=='u+0'.and.all(abs(item%mapping%scale-[0.25_rk, &
                30.0_rk])<1.0e-10_rk).and. &
                all(target%scene%textures%items(item%texture)%pixels==loaded%scene%textures%items(1)%pixels),expected=.true.)
            ti=ti+1
        end associate
        call check_field_inputs(ut,ti,loaded,project)
        call check_spatial_fields(ut,ti)
    end subroutine check_generated_field

    subroutine check_field_inputs(ut,ti,doc,project)
        use, intrinsic :: iso_fortran_env, only: int32,int64
        use forcad_studio_edit_history, only: document_undo_stamp,undo_document_edit,redo_document_edit,document_undo_result_t
        use forcad_studio_materials, only: same_mapping
        use forcad_studio_project_merge, only: merge_studio_document
        use forcad_studio_scene, only: commit_studio_texture
        use forcad_studio_textures, only: texture_count
        type(unit_tests),intent(inout) :: ut
        integer,intent(inout) :: ti
        type(studio_document_t),intent(inout) :: doc
        character(*),intent(in) :: project
        character(*),parameter :: formula='mix(frac(Bands*u),frac(Bands*v),Tone)'
        character(*),parameter :: renamed='mix(frac(Rings*u),frac(Rings*v),Tone)'
        type(studio_document_t) :: loaded,target
        type(document_undo_result_t) :: undo
        character(:),allocatable :: error
        integer :: bands,tone,other,driver,image,n,solid
        integer(int32),allocatable :: pixels(:,:)
        integer(int64) :: before,revision
        logical :: changed,ok

        bands=0
        tone=0
        other=0
        call manage_parameter(doc,'create',bands,'Bands','2','number',unit_mm,changed,error)
        if (setup_failed(ut, ti, check_group, error, changed)) return
        call manage_parameter(doc,'create',tone,'Tone','0.25','number',unit_mm,changed,error)
        if (setup_failed(ut, ti, check_group, error, changed)) return
        call manage_parameter(doc,'create',other,'Other','4','number',unit_mm,changed,error)
        if (setup_failed(ut, ti, check_group, error, changed)) return
        driver=doc%patches%design%persistent_id(bands)
        changed=commit_studio_texture(doc%scene,doc%patches,'Panel',error,field=formula)
        if (setup_failed(ut, ti, check_group, error, changed)) return
        associate(item=>doc%scene%library%items(1))
            image=item%texture
            ok=allocated(item%inputs)
            if(ok)ok=size(item%inputs)==2.and.any(item%inputs%parameter==driver).and. &
                any(item%inputs%parameter==doc%patches%design%persistent_id(tone))
            call ut%test(ti)%check(name='Field links referenced Numbers once per input', &
                group='studio_project_file',res=ok,expected=.true.)
            ti=ti+1
        end associate
        allocate(pixels,source=doc%scene%textures%items(image)%pixels)
        n=texture_count(doc%scene%textures)
        call manage_parameter(doc,'set',other,'','8','number',unit_mm,changed,error)
        call ut%test(ti)%check(name='An unrelated parameter edit leaves the generated image in place', &
            group='studio_project_file',res=changed.and.doc%scene%library%items(1)%texture==image.and. &
            texture_count(doc%scene%textures)==n,expected=.true.)
        ti=ti+1
        before=document_undo_stamp(doc)
        call manage_parameter(doc,'delete',bands,'','','',unit_mm,changed,error)
        call ut%test(ti)%check(name='A referenced Number cannot be deleted while its field is active', &
            group='studio_project_file',res=.not.changed.and.len(error)>0.and.document_undo_stamp(doc)==before.and. &
            doc%patches%design%model%id('Bands')==bands.and.doc%scene%library%items(1)%field==formula,expected=.true.)
        ti=ti+1
        call manage_parameter(doc,'set',tone,'','1.5','number',unit_mm,changed,error)
        ok=same_number(doc%patches%design%model,tone,0.25_rk)
        call ut%test(ti)%check(name='Bad blend rolls back Number, field pixels and history', &
            group='studio_project_file',res=.not.changed.and.len(error)>0.and.ok.and. &
            document_undo_stamp(doc)==before.and.doc%scene%library%items(1)%texture==image.and. &
            all(doc%scene%textures%items(image)%pixels==pixels),expected=.true.)
        ti=ti+1
        call manage_parameter(doc,'rename',bands,'Rings','','',unit_mm,changed,error)
        call ut%test(ti)%check(name='A rename updates both field tokens without replacing the image', &
            group='studio_project_file',res=changed.and.doc%scene%library%items(1)%field==renamed.and. &
            doc%scene%library%items(1)%texture==image.and.texture_count(doc%scene%textures)==n,expected=.true.)
        ti=ti+1
        call undo_document_edit(doc,undo)
        call ut%test(ti)%check(name='One Undo restores the parameter name and original formula', &
            group='studio_project_file',res=undo%changed.and.document_undo_stamp(doc)==before.and. &
            doc%patches%design%model%id('Bands')==bands.and.doc%scene%library%items(1)%field==formula,expected=.true.)
        ti=ti+1
        changed=redo_document_edit(doc,error)
        if (setup_failed(ut, ti, check_group, error, changed)) return
        call save_project_document(doc,project,error)
        if (setup_failed(ut, ti, check_group, error)) return
        call open_project_document(loaded,project,error)
        if (setup_failed(ut, ti, check_group, error)) return
        bands=loaded%patches%design%local_handle(driver)
        associate(item=>loaded%scene%library%items(1))
            image=item%texture
            ok=item%field==renamed.and.loaded%patches%design%model%id('Rings')==bands.and.bands>0
            ok=ok.and.same_number(loaded%patches%design%model,bands,2.0_rk)
            ok=ok.and.same_mapping(item%mapping,doc%scene%library%items(1)%mapping)
            if(ok)ok=all(loaded%scene%textures%items(image)%pixels==pixels)
            call ut%test(ti)%check(name='FCAD preserves field name, ID, pixels and placement', &
                group='studio_project_file',res=ok.and..not.loaded%modified(),expected=.true.)
            ti=ti+1
        end associate
        before=document_undo_stamp(loaded)
        solid=loaded%patches%patch_count(3)
        revision=loaded%patches%patch_revision(3,solid)
        call manage_parameter(loaded,'set',bands,'','4','number',unit_mm,changed,error)
        if (setup_failed(ut, ti, check_group, error, changed)) return
        image=loaded%scene%library%items(1)%texture
        ! At (32,225) both tile coordinates equal 31.5 / 256, below either ramp's first wrap.
        call ut%test(ti)%check(name='Edited reopened field changes pattern without resampling solid', &
            group='studio_project_file',res=changed.and.loaded%scene%textures%items(image)%pixels(32,225)>pixels(32,225).and. &
            loaded%patches%patch_revision(3,solid)==revision,expected=.true.)
        ti=ti+1
        call undo_document_edit(loaded,undo)
        ok=undo%changed.and.document_undo_stamp(loaded)==before.and..not.loaded%modified()
        associate(item=>loaded%scene%library%items(1))
            if(ok)ok=all(loaded%scene%textures%items(item%texture)%pixels==pixels)
        end associate
        changed=redo_document_edit(loaded,error)
        call ut%test(ti)%check(name='Undo and Redo restore the field and its input as one edit',group='studio_project_file', &
            res=ok.and.changed.and.loaded%scene%library%items(1)%texture==image.and. &
            loaded%scene%textures%items(image)%pixels(32,225)>pixels(32,225),expected=.true.)
        ti=ti+1
        call reset_project_document(target,.false.)
        target%model_unit=unit_mm
        other=0
        call manage_parameter(target,'create',other,'Rings','8','number',unit_mm,changed,error)
        if (setup_failed(ut, ti, check_group, error, changed)) return
        changed=merge_studio_document(target,loaded,error)
        if (setup_failed(ut, ti, check_group, error, changed)) return
        call manage_parameter(target,'set',other,'','3','number',unit_mm,changed,error)
        associate(item=>target%scene%library%items(1))
            ok=changed
            if(allocated(item%inputs))ok=ok.and.size(item%inputs)==0
            if(ok)ok=all(target%scene%textures%items(item%texture)%pixels==loaded%scene%textures%items(image)%pixels)
            call ut%test(ti)%check(name='Pasted field keeps pixels despite a matching target Number', &
                group='studio_project_file',res=ok,expected=.true.)
            ti=ti+1
        end associate
        call check_volume_field(ut,ti,loaded,project)
        call check_texture_bindings(ut,ti,doc,project)
    contains
        pure logical function same_number(design,id,expected) result(matches)
            use forcad_core, only: model
            type(model),intent(in) :: design
            integer,intent(in) :: id
            real(rk),intent(in) :: expected
            real(rk) :: value
            logical :: found
            integer :: powers(2)

            call design%parameter(id,value,found,powers)
            matches=found.and.value==expected.and.all(powers==0)
        end function same_number
    end subroutine check_field_inputs

    subroutine check_texture_bindings(ut,ti,doc,project)
        use forcad_studio_materials, only: field_resolution,first_mapping
        use forcad_studio_edit_history, only: document_undo_stamp,undo_document_edit,document_undo_result_t
        use forcad_studio_scene, only: commit_studio_material,commit_studio_texture
        use, intrinsic :: iso_fortran_env, only: int64
        type(unit_tests),intent(inout) :: ut
        integer,intent(inout) :: ti
        type(studio_document_t),intent(inout) :: doc
        character(*),intent(in) :: project
        type(studio_document_t) :: loaded
        type(document_undo_result_t) :: undo
        character(:),allocatable :: error
        integer :: length,angle,solid,driver,image,handle
        integer(int64) :: before
        logical :: changed

        changed=commit_studio_texture(doc%scene,doc%patches,'Panel',error,pixels=96)
        if (setup_failed(ut, ti, check_group, error, changed)) return
        before=document_undo_stamp(doc)
        changed=commit_studio_texture(doc%scene,doc%patches,'Panel',error,pixels=0)
        call ut%test(ti)%check(name='Bad resolution preserves selected field resolution and history', &
            group='studio_project_file',res=.not.changed.and.len(error)>0.and.document_undo_stamp(doc)==before.and. &
            field_resolution(doc%scene%library%items(1),doc%scene%textures)==96,expected=.true.)
        ti=ti+1
        length=0
        angle=0
        call manage_parameter(doc,'create',length,'TileHeight','40 mm','length',unit_mm,changed,error)
        if (setup_failed(ut, ti, check_group, error, changed)) return
        call manage_parameter(doc,'create',angle,'Tilt','45 deg','angle',unit_mm,changed,error)
        if (setup_failed(ut, ti, check_group, error, changed)) return
        solid=doc%patches%patch_count(3)
        handle=doc%patches%design%model%id('Other')
        driver=doc%patches%design%persistent_id(handle)
        changed=commit_studio_material(doc%scene,3,[solid],catalog=doc%patches,action='bind',name='Panel', &
            channel='tile_v',parameter=driver,error=error)
        call ut%test(ti)%check(name='Cylindrical tile height requires a Length', &
            group='studio_project_file',res=.not.changed.and.len(error)>0,expected=.true.)
        ti=ti+1
        changed=commit_studio_material(doc%scene,3,[solid],catalog=doc%patches,action='bind',name='Panel', &
            channel='tile_u',parameter=driver,error=error)
        if (setup_failed(ut, ti, check_group, error, changed)) return
        changed=commit_studio_material(doc%scene,3,[solid],catalog=doc%patches,action='bind',name='Panel', &
            channel='tile_v',parameter=doc%patches%design%persistent_id(length),error=error)
        if (setup_failed(ut, ti, check_group, error, changed)) return
        changed=commit_studio_material(doc%scene,3,[solid],catalog=doc%patches,action='bind',name='Panel', &
            channel='rotation',parameter=doc%patches%design%persistent_id(angle),error=error)
        if (setup_failed(ut, ti, check_group, error, changed)) return
        ! Changing a field input regenerates at the chosen resolution.
        handle=doc%patches%design%model%id('Rings')
        call manage_parameter(doc,'set',handle,'','3','number',unit_mm,changed,error)
        if (setup_failed(ut, ti, check_group, error, changed)) return
        call save_project_document(doc,project,error)
        if (setup_failed(ut, ti, check_group, error)) return
        call open_project_document(loaded,project,error)
        if (setup_failed(ut, ti, check_group, error)) return
        associate(item=>loaded%scene%library%items(1))
            image=item%texture
            call ut%test(ti)%check(name='Links reopen in model and angular units with saved field size', &
                group='studio_project_file',res=all(item%bindings(first_mapping:first_mapping+1)>0).and. &
                all(abs(item%mapping%scale-[8.0_rk,4.0_rk])<1.0e-10_rk).and. &
                abs(item%mapping%angle/radians_per_degree-45)<1.0e-10_rk.and. &
                field_resolution(item,loaded%scene%textures)==96,expected=.true.)
            ti=ti+1
        end associate
        handle=loaded%patches%design%local_handle(driver)
        call manage_parameter(loaded,'set',handle,'','5','number',unit_mm,changed,error)
        if (setup_failed(ut, ti, check_group, error, changed)) return
        changed=loaded%scene%library%items(1)%mapping%scale(1)==5.and.loaded%scene%library%items(1)%texture==image
        call undo_document_edit(loaded,undo)
        call ut%test(ti)%check(name='Undo restores linked tile size without regenerating the field', &
            group='studio_project_file',res=changed.and.undo%changed.and.loaded%scene%library%items(1)%mapping%scale(1)==8.and. &
            loaded%scene%library%items(1)%texture==image,expected=.true.)
        ti=ti+1
    end subroutine check_texture_bindings

    subroutine check_spatial_fields(ut,ti)
        use forcad_render, only: texture_mapping_t => texture_mapping, projection_planar, projection_box
        use forcad_studio_materials, only: material_definition,append_material
        use forcad_studio_scene, only: commit_studio_texture
        use forcad_studio_textures, only: texture_count
        use forcad_studio_edit_history, only: undo_document_edit,document_undo_result_t
        type(unit_tests),intent(inout) :: ut
        integer,intent(inout) :: ti
        type(studio_document_t) :: doc
        type(document_undo_result_t) :: undo
        type(texture_mapping_t) :: mapping
        character(:),allocatable :: error
        type(material_definition) :: item
        character(8),parameter :: names(3)=[character(8)::'Left','Right','Separate']
        integer :: i,number,images(3)
        logical :: changed,ok

        call reset_project_document(doc,.false.)
        number=0
        call manage_parameter(doc,'create',number,'Blend','0','number',unit_mm,changed,error)
        if (setup_failed(ut, ti, check_group, error, changed)) return
        item%value%rgb=[180,180,180]
        do i=1,3
            item%name=names(i)
            call append_material(doc%scene%library,item)
            mapping%projection=merge(projection_planar,projection_box,i==1)
            mapping%scale=[real(i,rk),2.0_rk]
            changed=commit_studio_texture(doc%scene,doc%patches,names(i),error,mapping=mapping, &
                field=merge('mix(u,v,Blend)  ','mix(u,1-v,Blend)',i<3))
            if (setup_failed(ut, ti, check_group, error, changed)) return
        end do
        ok=texture_count(doc%scene%textures)==1
        call manage_parameter(doc,'set',number,'','0.5','number',unit_mm,changed,error)
        if (setup_failed(ut, ti, check_group, error, changed)) return
        images=doc%scene%library%items%texture
        call ut%test(ti)%check(name='Matching fields share the edited tile across spatial placements', &
            group='studio_project_file',res=ok.and.images(1)==images(2).and.images(1)/=1,expected=.true.)
        ti=ti+1
        call ut%test(ti)%check(name='Equal pixels diverge when distinct formulas change input', &
            group='studio_project_file',res=images(1)/=images(3).and.texture_count(doc%scene%textures)==3,expected=.true.)
        ti=ti+1
        call undo_document_edit(doc,undo)
        call ut%test(ti)%check(name='One Undo recovers the original tile across all projections', &
            group='studio_project_file',res=undo%changed.and.all(doc%scene%library%items%texture==1),expected=.true.)
        ti=ti+1
    end subroutine check_spatial_fields

    subroutine check_volume_field(ut,ti,doc,project)
        use, intrinsic :: iso_fortran_env, only: int64
        use forcad_render, only: texture_mapping_t => texture_mapping, projection_uv, projection_uvw, texture_t => texture
        use forcad_studio_edit_history, only: document_undo_stamp,undo_document_edit,redo_document_edit,document_undo_result_t
        use forcad_studio_project_merge, only: merge_studio_document
        use forcad_studio_scene, only: commit_studio_texture
        use forcad_studio_textures, only: texture_dimensions
        type(unit_tests),intent(inout) :: ut
        integer,intent(inout) :: ti
        type(studio_document_t),intent(inout) :: doc
        character(*),intent(in) :: project
        type(studio_document_t) :: loaded,target
        type(document_undo_result_t) :: undo
        type(texture_mapping_t),parameter :: volume=texture_mapping_t(projection=projection_uvw,repeat=.false.)
        type(texture_t) :: tile
        character(:),allocatable :: error
        integer :: unit,bytes,image,previous,tone,handle
        integer(int64) :: before
        logical :: changed,ok

        previous=doc%scene%library%items(1)%texture
        before=document_undo_stamp(doc)
        changed=commit_studio_texture(doc%scene,doc%patches,'Panel',error,mapping=volume)
        if (setup_failed(ut, ti, check_group, error, changed)) return
        image=doc%scene%library%items(1)%texture
        call ut%test(ti)%check(name='Changing a linked tile to UVW creates one six-face image',group='studio_project_file', &
            res=image/=previous.and.all(texture_dimensions(doc%scene%textures,image)==[1536,256]),expected=.true.)
        ti=ti+1
        call undo_document_edit(doc,undo)
        ok=undo%changed.and.document_undo_stamp(doc)==before.and.doc%scene%library%items(1)%texture==previous
        changed=redo_document_edit(doc,error)
        call ut%test(ti)%check(name='One Undo and Redo switch the domain and baked image together',group='studio_project_file', &
            res=ok.and.changed.and.doc%scene%library%items(1)%texture==image.and. &
            doc%scene%library%items(1)%mapping%projection==projection_uvw,expected=.true.)
        ti=ti+1

        handle=0
        call manage_parameter(doc,'create',handle,'W','0.5','number',unit_mm,changed,error)
        if (setup_failed(ut, ti, check_group, error, changed)) return
        changed=commit_studio_texture(doc%scene,doc%patches,'Panel',error,field='mix(u,w,Tone)')
        if (setup_failed(ut, ti, check_group, error, changed)) return
        before=document_undo_stamp(doc)
        changed=commit_studio_texture(doc%scene,doc%patches,'Panel',error,mapping=texture_mapping_t())
        call ut%test(ti)%check(name='Domain changes cannot bind W to a project Number', &
            group='studio_project_file',res=.not.changed.and.len(error)>0.and.document_undo_stamp(doc)==before,expected=.true.)
        ti=ti+1
        call save_project_document(doc,project,error)
        if (setup_failed(ut, ti, check_group, error)) return
        call open_project_document(loaded,project,error)
        if (setup_failed(ut, ti, check_group, error)) return
        open(newunit=unit,file=project,status='old',access='stream',form='unformatted',action='readwrite')
        inquire(unit,size=bytes)
        write(unit,pos=bytes-integer_units+1)2
        close(unit)
        associate(item=>loaded%scene%library%items(1))
            image=item%texture
            ok=item%mapping%projection==projection_uvw.and.item%field=='mix(u,w,Tone)'
            if(ok)ok=size(item%inputs)==1.and.item%inputs(1)%name=='Tone'
            if(ok)ok=all(loaded%scene%textures%items(image)%pixels == &
                doc%scene%textures%items(doc%scene%library%items(1)%texture)%pixels)
            call ut%test(ti)%check(name='FCAD reopens UVW with only the referenced Number linked', &
                group='studio_project_file',res=ok.and..not.loaded%modified(),expected=.true.)
            ti=ti+1
        end associate
        call open_project_document(loaded,project,error)
        call ut%test(ti)%check(name='An invalid view flag leaves the active project intact', &
            group='studio_project_file',res=len(error)>0.and.loaded%scene%library%items(1)%texture==image,expected=.true.)
        ti=ti+1
        tone=loaded%patches%design%model%id('Tone')
        call manage_parameter(loaded,'set',tone,'','1','number',unit_mm,changed,error)
        if (setup_failed(ut, ti, check_group, error, changed)) return
        previous=image
        image=loaded%scene%library%items(1)%texture
        associate(p=>loaded%scene%textures%items(image)%pixels)
            call ut%test(ti)%check(name='A changed blend evaluates W across both end faces',group='studio_project_file', &
                res=image/=previous.and.all(p(1025:1280,:)==0).and.all(p(1281:,:)==int(z'FFFFFF')),expected=.true.)
            ti=ti+1
        end associate
        call reset_project_document(target,.false.)
        target%model_unit=unit_mm
        changed=merge_studio_document(target,loaded,error)
        if (setup_failed(ut, ti, check_group, error, changed)) return
        associate(item=>target%scene%library%items(1))
            call ut%test(ti)%check(name='UVW paste freezes Number and keeps normalized coordinates', &
                group='studio_project_file',res=item%mapping%projection==projection_uvw.and.index(item%field,'mix(u,w,')==1.and. &
                index(item%field,'Tone')==0.and.all(target%scene%textures%items(item%texture)%pixels== &
                loaded%scene%textures%items(image)%pixels),expected=.true.)
            ti=ti+1
        end associate
        allocate(tile%pixels(2,2),source=0)
        changed=commit_studio_texture(loaded%scene,loaded%patches,'Panel',error,image=tile)
        if (setup_failed(ut, ti, check_group, error, changed)) return
        before=document_undo_stamp(loaded)
        changed=commit_studio_texture(loaded%scene,loaded%patches,'Panel',error,mapping=volume)
        call ut%test(ti)%check(name='Image replacing UVW resets UV and rejects volume projection', &
            group='studio_project_file',res=.not.changed.and.len(error)>0.and.document_undo_stamp(loaded)==before.and. &
            loaded%scene%library%items(1)%mapping%projection==projection_uv,expected=.true.)
        ti=ti+1
        changed=commit_studio_texture(loaded%scene,loaded%patches,'Panel',error,field='W')
        if (setup_failed(ut, ti, check_group, error, changed)) return
        before=document_undo_stamp(loaded)
        changed=commit_studio_texture(loaded%scene,loaded%patches,'Panel',error,mapping=volume)
        call ut%test(ti)%check(name='A tile Number named W cannot become a UVW coordinate', &
            group='studio_project_file',res=.not.changed.and.len(error)>0.and.document_undo_stamp(loaded)==before,expected=.true.)
        ti=ti+1
    end subroutine check_volume_field

    subroutine check_project_textures(ut,ti,doc,loaded,project)
        use, intrinsic :: iso_fortran_env, only: int64
        use forcad_studio_edit_history, only: document_undo_stamp
        use forcad_render, only: texture_t => texture, texture_mapping_t => texture_mapping, projection_planar, &
            projection_uv, projection_cylindrical, projection_spherical, projection_box, projection_triplanar
        use forcad_studio_textures, only: texture_count
        use forcad_studio_materials, only: same_mapping,read_light,first_mapping
        use forcad_studio_lights, only: light_set,read_lights,read_environment
        use forcad_studio_scene, only: commit_studio_texture,undo_studio_material,redo_studio_material,studio_material_replay
        use forcad_studio_document, only: studio_redo_entry_t,undo_document_merge,redo_document_merge
        use forcad_studio_project_merge, only: merge_studio_document
        type(unit_tests),intent(inout) :: ut
        integer,intent(inout) :: ti
        type(studio_document_t),intent(inout) :: doc,loaded
        character(*),intent(in) :: project
        type(studio_document_t) :: target
        type(studio_redo_entry_t) :: replay
        type(texture_t) :: image
        type(studio_material_replay) :: restore
        type(texture_mapping_t) :: mapping,box
        type(render_settings) :: light
        type(light_set) :: lights
        type(material_library) :: definitions
        integer(int64) :: before
        character(:),allocatable :: error
        character(len('ForCAD Studio project')) :: signature
        integer :: unit,version,metadata(14),design_unit,status,position
        logical :: changed

        allocate(image%pixels(2,2),source=121)
        changed=commit_studio_texture(doc%scene,doc%patches,'Panel',error,image=image)
        if (setup_failed(ut, ti, check_group, error, changed)) return
        allocate(image%pixels(2,2))
        image%pixels=reshape([255,225,12,100],[2,2])
        mapping%projection=projection_planar
        mapping%repeat=.false.
        mapping%scale=[2,3]
        mapping%offset=[0.25_rk,-0.5_rk]
        mapping%origin=[4,5,6]
        mapping%y=[0,0,1]
        mapping%angle=37*radians_per_degree
        changed=commit_studio_texture(doc%scene,doc%patches,'Panel',error,mapping=mapping,image=image)
        if (setup_failed(ut, ti, check_group, error, changed)) return
        call ut%test(ti)%check(name='Replacing the last link releases the previous pixel array',group='studio_project_file', &
            res=.not.allocated(doc%scene%textures%items(1)%pixels).and.allocated(doc%scene%textures%items(2)%pixels), &
            expected=.true.)
        ti=ti+1
        call undo_studio_material(doc%scene,doc%patches,restore)
        call ut%test(ti)%check(name='Undo restores the detached image without its source file',group='studio_project_file', &
            res=doc%scene%library%items(1)%texture==1.and.all(doc%scene%textures%items(1)%pixels==121).and. &
            .not.allocated(doc%scene%textures%items(2)%pixels),expected=.true.)
        ti=ti+1
        changed=redo_studio_material(doc%scene,restore,doc%patches)
        call ut%test(ti)%check(name='Redo restores pixels, filters and mapping together',group='studio_project_file', &
            res=changed.and.same_mapping(doc%scene%library%items(1)%mapping,mapping).and. &
            all(doc%scene%textures%items(2)%pixels==reshape([255,225,12,100],[2,2])).and. &
            allocated(doc%scene%textures%items(2)%mips),expected=.true.)
        ti=ti+1
        changed=commit_studio_texture(doc%scene,doc%patches,'Trim',error,texture=2)
        if (setup_failed(ut, ti, check_group, error, changed)) return
        call save_project_document(doc,project,error,remember_path=.true.)
        if (setup_failed(ut, ti, check_group, error)) return
        call open_project_document(loaded,project,error)
        if (setup_failed(ut, ti, check_group, error)) return
        call ut%test(ti)%check(name='The sole shared image reopens with exact compressed pixels', &
            group='studio_project_file',res=texture_count(loaded%scene%textures)==1.and. &
            all(loaded%scene%library%items%texture==[1,0,1]).and. &
            all(loaded%scene%textures%items(1)%pixels==reshape([255,225,12,100],[2,2])),expected=.true.)
        ti=ti+1
        call ut%test(ti)%check(name='Planar and UV mappings remain independent across a round trip',group='studio_project_file', &
            res=same_mapping(loaded%scene%library%items(1)%mapping,mapping).and. &
            loaded%scene%library%items(3)%mapping%projection==projection_uv.and..not.loaded%modified(),expected=.true.)
        ti=ti+1
        changed=commit_studio_texture(doc%scene,doc%patches,'Panel',error,mapping=mapping)
        call ut%test(ti)%check(name='An identical mapping does not dirty the saved document',group='studio_project_file', &
            res=.not.changed.and.len(error)==0.and..not.doc%modified(),expected=.true.)
        ti=ti+1
        mapping%scale(1)=0
        changed=commit_studio_texture(doc%scene,doc%patches,'Panel',error,mapping=mapping)
        call ut%test(ti)%check(name='Invalid tile sizes cannot change a reference',group='studio_project_file', &
            res=.not.changed.and.len(error)>0.and..not.doc%modified(),expected=.true.)
        ti=ti+1
        call reset_project_document(target,.false.)
        target%model_unit=unit_mm
        changed=merge_studio_document(target,loaded,error)
        if (setup_failed(ut, ti, check_group, error, changed)) return
        associate(items=>target%scene%library%items)
            call ut%test(ti)%check(name='Paste converts planar frame and tile lengths, keeping UV offsets', &
                group='studio_project_file',res=all(abs(items(1)%mapping%origin-[40,50,60])<1.0e-10_rk).and. &
                all(abs(items(1)%mapping%scale-[20,30])<1.0e-10_rk).and.all(abs(items(1)%mapping%offset-mapping%offset)<=0).and. &
                all(abs(items(2)%mapping%scale-1)<=0).and.texture_count(target%scene%textures)==1,expected=.true.)
            ti=ti+1
        end associate
        call undo_document_merge(target,error,replay%merge)
        if (material_slots(target%scene%library)/=0) then
            call fail_case(ut, ti, check_group, error)
            return
        end if
        call ut%test(ti)%check(name='Undoing a paste evicts its last decoded image',group='studio_project_file', &
            res=.not.allocated(target%scene%textures%items(1)%pixels),expected=.true.)
        ti=ti+1
        call redo_document_merge(target,replay%merge,changed,error)
        if (setup_failed(ut, ti, check_group, error, changed)) return
        call ut%test(ti)%check(name='One merge Undo and Redo restores both links to the same image',group='studio_project_file', &
            res=all(target%scene%library%items%texture==1).and.texture_count(target%scene%textures)==1.and. &
            all(target%scene%textures%items(1)%pixels==loaded%scene%textures%items(1)%pixels),expected=.true.)
        ti=ti+1
        open(newunit=unit,file=project,status='old',access='stream',form='unformatted',action='readwrite')
        read(unit) signature,version,metadata,design_unit
        call read_materials(unit,definitions,status)
        if (.not. require_result(ut, ti, check_group, 'Verify texture project header', &
            status == 0)) return
        call read_light(unit,light,status)
        if(status==0)call read_lights(unit,lights,status)
        if(status==0)call read_environment(unit,lights,status)
        if (.not. require_result(ut, ti, check_group, 'Verify project lighting', &
            status == 0)) return
        inquire(unit,pos=position)
        write(unit,pos=position)999
        close(unit)
        call open_project_document(loaded,project,error)
        call ut%test(ti)%check(name='Dangling image IDs reject the file and retain open textures',group='studio_project_file', &
            res=len(error)>0.and.loaded%scene%library%items(1)%texture==1.and.texture_count(loaded%scene%textures)==1, &
            expected=.true.)
        ti=ti+1
        mapping%scale=[0.25_rk,3.0_rk]
        mapping%projection=projection_cylindrical
        changed=commit_studio_texture(doc%scene,doc%patches,'Panel',error,mapping=mapping)
        if (setup_failed(ut, ti, check_group, error, changed)) return
        mapping%projection=projection_spherical
        changed=commit_studio_texture(doc%scene,doc%patches,'Trim',error,mapping=mapping)
        if (setup_failed(ut, ti, check_group, error, changed)) return
        call save_project_document(doc,project,error)
        if (setup_failed(ut, ti, check_group, error)) return
        call open_project_document(loaded,project,error)
        if (setup_failed(ut, ti, check_group, error)) return
        mapping%projection=projection_cylindrical
        call ut%test(ti)%check(name='Round trip keeps the tilted axis and scale of a cylindrical map',group='studio_project_file', &
            res=same_mapping(loaded%scene%library%items(1)%mapping,mapping),expected=.true.)
        ti=ti+1
        call reset_project_document(target,.false.)
        target%model_unit=unit_mm
        changed=merge_studio_document(target,loaded,error)
        if (setup_failed(ut, ti, check_group, error, changed)) return
        associate(items=>target%scene%library%items)
            call ut%test(ti)%check(name='Only cylinder height and frame origins change units', &
                group='studio_project_file',res=all(abs(items(1)%mapping%scale-[0.25_rk,30.0_rk])<1.0e-10_rk).and. &
                all(abs(items(2)%mapping%origin-[40,50,60])<1.0e-10_rk).and.items(2)%mapping%projection==projection_spherical.and. &
                all(abs(items(2)%mapping%scale-mapping%scale)<=0),expected=.true.)
            ti=ti+1
        end associate
        mapping%projection=projection_box
        changed=commit_studio_texture(doc%scene,doc%patches,'Panel',error,mapping=mapping)
        if (setup_failed(ut, ti, check_group, error, changed)) return
        mapping%projection=projection_triplanar
        changed=commit_studio_texture(doc%scene,doc%patches,'Trim',error,mapping=mapping)
        if (setup_failed(ut, ti, check_group, error, changed)) return
        call save_project_document(doc,project,error)
        if (setup_failed(ut, ti, check_group, error)) return
        call open_project_document(loaded,project,error)
        if (setup_failed(ut, ti, check_group, error)) return
        call ut%test(ti)%check(name='Box and triplanar projections round trip with one shared image',group='studio_project_file', &
            res=loaded%scene%library%items(1)%mapping%projection==projection_box.and. &
            same_mapping(loaded%scene%library%items(3)%mapping,mapping).and.texture_count(loaded%scene%textures)==1,expected=.true.)
        ti=ti+1
        open(newunit=unit,file=project,status='old',access='stream',form='unformatted',action='readwrite')
        inquire(unit,size=position)
        write(unit,pos=position-2*integer_units+1)'FAIL'
        close(unit)
        call open_project_document(loaded,project,error)
        call ut%test(ti)%check(name='Invalid view marker preserves the project', &
            group='studio_project_file',res=len(error)>0.and.same_mapping(loaded%scene%library%items(3)%mapping,mapping), &
            expected=.true.)
        ti=ti+1

        ! Change only attachment. Both mappings store the canonical axes and origin.
        box=texture_mapping_t(projection=projection_box,scale=mapping%scale,offset=mapping%offset)
        changed=commit_studio_texture(doc%scene,doc%patches,'Panel',error,mapping=box)
        if (setup_failed(ut, ti, check_group, error, changed)) return
        before=document_undo_stamp(doc)
        box%patch_local=.true.
        changed=commit_studio_texture(doc%scene,doc%patches,'Panel',error,mapping=box)
        if (setup_failed(ut, ti, check_group, error, changed)) return
        call undo_studio_material(doc%scene,doc%patches,restore)
        call ut%test(ti)%check(name='Undo restores world placement and preserves tile settings', &
            group='studio_project_file',res=document_undo_stamp(doc)==before.and. &
            .not.doc%scene%library%items(1)%mapping%patch_local.and. &
            all(doc%scene%library%items(1)%mapping%scale==box%scale),expected=.true.)
        ti=ti+1
        changed=redo_studio_material(doc%scene,restore,doc%patches)
        call ut%test(ti)%check(name='One Redo restores attachment on the same image',group='studio_project_file', &
            res=changed.and.same_mapping(doc%scene%library%items(1)%mapping,box).and. &
            doc%scene%library%items(1)%texture==doc%scene%library%items(3)%texture,expected=.true.)
        ti=ti+1
        call save_project_document(doc,project,error)
        if (setup_failed(ut, ti, check_group, error)) return
        call open_project_document(loaded,project,error)
        if (setup_failed(ut, ti, check_group, error)) return
        open(newunit=unit,file=project,status='old',access='stream',form='unformatted',action='readwrite')
        read(unit) signature,version,metadata,design_unit
        associate(items=>loaded%scene%library%items)
            call ut%test(ti)%check(name='FCAD keeps world and local placement on one image', &
                group='studio_project_file',res=texture_count(loaded%scene%textures)==1.and. &
                same_mapping(items(1)%mapping,box).and.same_mapping(items(3)%mapping,mapping),expected=.true.)
            ti=ti+1
        end associate
        call read_materials(unit,definitions,status)
        if (.not. require_result(ut, ti, check_group, 'Verify material definitions', &
            status == 0)) return
        call read_light(unit,light,status)
        if(status==0)call read_lights(unit,lights,status)
        if(status==0)call read_environment(unit,lights,status)
        if (.not. require_result(ut, ti, check_group, 'Verify extended lighting', &
            status == 0)) return
        read(unit) metadata(:2),definitions%items(1)%bindings(first_mapping:),metadata(3:4), &
            box%scale,box%offset,box%angle,box%origin,box%x,box%y
        inquire(unit,pos=position)
        write(unit,pos=position)2
        close(unit)
        call open_project_document(loaded,project,error)
        call ut%test(ti)%check(name='A malformed attachment flag leaves the open material intact', &
            group='studio_project_file',res=len(error)>0.and.loaded%scene%library%items(1)%mapping%patch_local,expected=.true.)
        ti=ti+1
        open(newunit=unit,file=project,status='old',access='stream',form='unformatted',action='readwrite')
        write(unit,pos=position)1,[-1,0]
        close(unit)
        call open_project_document(loaded,project,error)
        call ut%test(ti)%check(name='An invalid anchor cannot silently discard patch attachment', &
            group='studio_project_file',res=len(error)>0.and.loaded%scene%library%items(1)%mapping%patch_local,expected=.true.)
        ti=ti+1
        call check_texture_anchor(ut,ti,loaded,target,project)
    end subroutine check_project_textures

    subroutine check_texture_anchor(ut,ti,source,target,project)
        use forcad_core, only: frame_t => frame
        use forcad_studio_document, only: texture_placement_warning
        use forcad_studio_scene, only: commit_studio_texture,texture_anchor_frame,studio_scene_set_visible
        use forcad_studio_project_merge, only: merge_studio_document
        use forcad_studio_selection, only: selection_target_t,selection_patch
        type(unit_tests),intent(inout) :: ut
        integer,intent(inout) :: ti
        type(studio_document_t),intent(inout) :: source,target
        character(*),intent(in) :: project
        type(frame_t) :: placement
        character(:),allocatable :: error,warning
        integer :: kind,id,anchor
        logical :: changed,valid

        id=source%patches%patch_count(3)
        call construct_studio_primitive(box_shape,'Frame',[1,2,3]*1.0_rk,[2,3,4]*1.0_rk,kind,anchor,error,source%patches)
        if (setup_failed(ut, ti, check_group, error)) return
        call refresh_studio_scene(source%scene,source%patches)
        changed=commit_studio_texture(source%scene,source%patches,'Panel',error,anchor=[kind,anchor])
        if (setup_failed(ut, ti, check_group, error, changed)) return
        call studio_scene_set_visible(source%scene,kind,anchor,.false.,catalog=source%patches)
        call save_project_document(source,project,error)
        if (setup_failed(ut, ti, check_group, error)) return
        call open_project_document(source,project,error)
        if (setup_failed(ut, ti, check_group, error)) return
        call texture_anchor_frame(source%scene,source%patches,source%scene%library%items(1)%anchor,placement,valid)
        call ut%test(ti)%check(name='FCAD resolves hidden anchors without making them visible',group='studio_project_file', &
            res=valid.and.all(abs(placement%origin-[1,2,3])<1.0e-10_rk).and. &
            .not.source%scene%catalog(kind)%entries(anchor)%visible.and. &
            allocated(source%scene%catalog(kind)%entries(anchor)%patch%controls).and. &
            .not.allocated(source%scene%catalog(kind)%entries(anchor)%patch%points),expected=.true.)
        ti=ti+1
        call reset_project_document(target,.false.)
        target%model_unit=unit_mm
        changed=merge_studio_document(target,source,error,[selection_target_t(selection_patch,id,kind)])
        if (setup_failed(ut, ti, check_group, error, changed)) return
        associate(item=>target%scene%library%items(1))
            call ut%test(ti)%check(name='Partial transfer captures omitted anchor in destination units', &
                group='studio_project_file', &
                res=all(item%anchor==0).and..not.item%mapping%patch_local.and. &
                all(abs(item%mapping%origin-[10,20,30])<1.0e-10_rk),expected=.true.)
            ti=ti+1
        end associate
        changed=merge_studio_document(target,source,error)
        if (setup_failed(ut, ti, check_group, error, changed)) return
        associate(item=>target%scene%library%items(3))
            call ut%test(ti)%check(name='Full transfer remaps anchor IDs and physical tile lengths',group='studio_project_file', &
                res=all(item%anchor==[kind,anchor+1]).and.item%mapping%patch_local.and. &
                all(abs(item%mapping%scale-10*source%scene%library%items(1)%mapping%scale)<1.0e-10_rk),expected=.true.)
            ti=ti+1
        end associate
        call source%patches%remove_many(reshape([kind,anchor],[2,1]),error)
        if (setup_failed(ut, ti, check_group, error)) return
        warning=texture_placement_warning(source,1,valid)
        call ut%test(ti)%check(name='Deleted anchors do not rebind to another visible member',group='studio_project_file', &
            res=.not.valid.and.index(warning,'anchor')>0,expected=.true.)
        ti=ti+1
        call source%patches%undo(kind,error)
        if (setup_failed(ut, ti, check_group, error)) return
        warning=texture_placement_warning(source,1,valid)
        call ut%test(ti)%check(name='Restoring the anchor recovers its shared placement',group='studio_project_file', &
            res=valid.and.len(warning)==0.and.all(source%scene%library%items(1)%anchor==[kind,anchor]),expected=.true.)
        ti=ti+1
    end subroutine check_texture_anchor

end module test_studio_project_file
