module test_studio_material_widgets
    use test_studio_checks, only: check_result, require_result, fail_case
    use forcad_studio_commands, only: undo_patch_command, redo_patch_command, view_ribbon_tab, model_ribbon_tab
    use forcad_studio_state, only: studio_t
    use qt, only: QToolButton, QImage, QColor, QApplication_processEvents, Qt_Key_Return, QThread_msleep
    use forcad_studio_edit_history, only: document_undo_stamp
    use forcad_studio_document, only: studio_document_t
    use forcad_studio_ui, only: invoke_command, import_workspace_texture, save_workspace_project, &
        apply_parameter_edit
    use forcad_studio_materials, only: material_count
    use forunittest, only: unit_tests
    use, intrinsic :: iso_fortran_env, only: int64
    use forcad_studio_units, only: unit_mm
    use forcad_render, only: projection_planar, projection_uv, projection_uvw, projection_cylindrical, &
        projection_spherical, projection_box, projection_triplanar
    use forcad_core, only: rk, frame_t => frame
    use forcad_studio_scene, only: get_studio_material
    use forcad_studio_status_hints, only: status_hint_text
    use test_studio_widget_fixtures, only: send_key, select_patch
    use test_studio_lighting_widgets, only: edit_sources, edit_lighting
    implicit none(type, external)
    private

    public :: check_material_editor

    character(*), parameter :: check_group = 'studio_material_widgets'

contains

    subroutine check_material_editor(ut, ti, w, directory, f, box)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        type(studio_t), target, intent(inout) :: w
        character(*), intent(in) :: directory
        type(frame_t), intent(in) :: f
        integer, intent(in) :: box
        type(QToolButton) :: button
        integer :: rgb(3),opacity,metallic,roughness,top
        integer(int64) :: stamp,revision,first
        logical :: ok

        call select_patch(w, box,3)
        call w%widgets%ribbon_tabs%setCurrentIndex(view_ribbon_tab)
        call w%window%resize(800,620)
        call QApplication_processEvents()
        call w%widgets%viewport_switch(3)%click()
        call edit_sources(ut, ti, w, directory, box)
        top=w%columns%y()
        stamp=document_undo_stamp(w%document)
        revision=w%document%scene%catalog(3)%entries(box)%revision
        call w%command_ribbon%findChild('studioObjectColorButton',button)
        call button%click()
        call QApplication_processEvents()
        associate(m=>w%material)
            call check_result(ut, ti, check_group, &
                'Material editor fits the compact strip without moving the scene',m%active.and.m%bar%isVisible().and. &
                m%bar%height()<=w%tool_strip%height().and.w%columns%y()==top)
            call m%field(3)%setText('71')
            call send_key(m%field(3),Qt_Key_Return)
            first=document_undo_stamp(w%document)
            call m%field(4)%setText('101')
            call send_key(m%field(4),Qt_Key_Return)
            call check_result(ut, ti, check_group, &
                'Invalid roughness creates no Undo and keeps the editor open',first/=stamp.and.m%active.and. &
                m%field(4)%text()==''.and.document_undo_stamp(w%document)==first)
            call m%field(4)%setText('0')
            call send_key(m%field(4),Qt_Key_Return)
            call m%field(1)%setText('#2266DD')
            call send_key(m%field(1),Qt_Key_Return)
            call m%field(2)%setText('60')
            call send_key(m%field(2),Qt_Key_Return)
            call get_studio_material(w%document%scene,3,box,rgb,opacity,metallic,roughness)
            ok=all(rgb==[34,102,221]).and.opacity==153.and.metallic==71.and.roughness==0
            call check_result(ut, ti, check_group, &
                'Finish changes retain the sampled patch',ok.and.w%document%scene%catalog(3)%entries(box)%revision==revision)
            call edit_lighting(ut, ti, w, f, box)
            first=document_undo_stamp(w%document)
            call m%reset%click()
            call get_studio_material(w%document%scene,3,box,rgb,opacity,metallic,roughness)
            ok=opacity==255.and.metallic==-1.and.roughness==-1
            call invoke_command(w,undo_patch_command)
            call get_studio_material(w%document%scene,3,box,rgb,opacity,metallic,roughness)
            call check_result(ut, ti, check_group, &
                'Reset is a single appearance edit',ok.and.document_undo_stamp(w%document)==first.and. &
                all(rgb==[34,102,221]).and.opacity==153.and.metallic==71.and.roughness==0)
        end associate
        call invoke_command(w,redo_patch_command)
        call get_studio_material(w%document%scene,3,box,rgb,opacity,metallic,roughness)
        call check_result(ut, ti, check_group, &
            'Redo clears the finish and restores opaque display',metallic==-1.and.roughness==-1.and.opacity==255)
        call shared_material(ut, ti, w, directory, f, box, button)
        call w%window%resize(1200,800)
        call w%widgets%ribbon_tabs%setCurrentIndex(model_ribbon_tab)
        call QApplication_processEvents()
    end subroutine check_material_editor

    subroutine shared_material(ut, ti, w, directory, f, box, button)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        type(studio_t), target, intent(inout) :: w
        character(*), intent(in) :: directory
        type(frame_t), intent(in) :: f
        integer, intent(in) :: box
        type(QToolButton),intent(inout) :: button
        character(:),allocatable :: error
        integer :: id,driver,rgb(3),opacity,roughness,slot,image,updated
        integer(int64) :: before
        logical :: changed

        driver=0
        call apply_parameter_edit(w,'create',driver,'FinishInput','17.5','number',unit_mm,changed,error)
        id=0
        call apply_parameter_edit(w,'create',id,'TintPath','25 mm','length',unit_mm,changed,error)
        id=0
        call apply_parameter_edit(w,'create',id,'SurfaceFinish','2 * FinishInput','number',unit_mm,changed,error)
        call select_patch(w, box,3)
        call button%click()
        before=document_undo_stamp(w%document)
        associate(m=>w%material,scene=>w%document%scene)
            call m%mode%setCurrentIndex(1)
            call QApplication_processEvents()
            call check_result(ut, ti, check_group, &
                'Library fits one compact strip',m%pages(2)%isVisible().and.m%bar%width()<=800.and.w%window%width()==800)
            call m%name%setText('Panel')
            call m%create%click()
            call check_result(ut, ti, check_group, &
                'New material assigns one shared definition',m%linked>0.and.material_count(scene%library)==1)
            call invoke_command(w,undo_patch_command)
            call check_result(ut, ti, check_group, &
                'Undo removes both assignment and definition',material_count(scene%library)==0.and. &
                document_undo_stamp(w%document)==before)
            call invoke_command(w,redo_patch_command)
            call check_result(ut, ti, check_group, &
                'Material Redo keeps the selected object and editor active',m%active.and.m%linked>0.and.m%bar%isVisible())
            slot=m%linked
            call edit_ray_detail(ut, ti, w, slot)
            call m%mode%setCurrentIndex(1)
            call m%face%setCurrentIndex(5)
            call m%attach%click()
            call m%field(3)%setText('64')
            call send_key(m%field(3),Qt_Key_Return)
            call check_result(ut, ti, check_group, 'A face and its volume can share one finish',m%linked>0.and. &
                scene%catalog(3)%entries(box)%face_ids(5)==m%linked.and.m%field(3)%text()=='64')
            call m%mode%setCurrentIndex(1)
            slot=m%linked
            before=document_undo_stamp(w%document)
            call m%name%setText('Panel')
            call m%rename%click()
            call check_result(ut, ti, check_group, &
                'Renaming to the current material name adds no Undo',document_undo_stamp(w%document)==before)
            call m%name%setText('panel')
            call m%rename%click()
            call check_result(ut, ti, check_group, &
                'A case-sensitive rename preserves volume and face links',m%choice%currentText()=='panel'.and. &
                scene%catalog(3)%entries(box)%material_id==slot.and.scene%catalog(3)%entries(box)%face_ids(5)==slot.and. &
                scene%library%items(slot)%name=='panel')
            call invoke_command(w,undo_patch_command)
            call check_result(ut, ti, check_group, &
                'One Undo restores the previous material name',document_undo_stamp(w%document)==before.and. &
                scene%library%items(slot)%name=='Panel'.and.m%choice%currentText()=='Panel')
            call edit_texture(ut, ti, w, directory, f, box, slot)
            call edit_texture_field(ut, ti, w, box, slot)
            call m%name%setText('Inset')
            call m%create%click()
            call m%mode%setCurrentText('Links')
            call m%channel%setCurrentIndex(2)
            call m%parameter%setCurrentText('SurfaceFinish')
            call m%link%click()
            call get_studio_material(scene,3,box,rgb,opacity,roughness=roughness,face=5)
            call check_result(ut, ti, check_group, &
                'Face roughness follows the project Number',roughness==35.and..not.m%field(4)%isEnabled())
            call get_studio_material(scene,3,box,rgb,opacity,roughness=roughness,face=6)
            call check_result(ut, ti, check_group, &
                'A copied finish is independent on the opposite face',roughness==-1.and.material_count(scene%library)==2)
            call m%mode%setCurrentText('Field')
            call m%formula%setText('frac(SurfaceFinish*u)')
            call send_key(m%formula,Qt_Key_Return)
            slot=m%linked
            image=scene%library%items(slot)%texture
            call apply_parameter_edit(w,'rename',id,'Sheen','','number',unit_mm,changed,error)
            call check_result(ut, ti, check_group, 'A linked material parameter can be renamed',changed.and.len(error)==0)
            call check_result(ut, ti, check_group, &
                'Rename updates the field editor without regenerating the image',image>0.and. &
                m%formula%text()=='frac(Sheen*u)'.and.scene%library%items(slot)%texture==image)
            call apply_parameter_edit(w,'set',driver,'','33.5','number',unit_mm,changed,error)
            call get_studio_material(scene,3,box,rgb,opacity,roughness=roughness,face=5)
            updated=scene%library%items(slot)%texture
            call check_result(ut, ti, check_group, 'Dependent expressions update the linked face',changed.and.roughness==67)
            call check_result(ut, ti, check_group, &
                'Dependent Number propagates driver changes to the field',updated>0.and.updated/=image)
            before=document_undo_stamp(w%document)
            call apply_parameter_edit(w,'set',driver,'','50.5','number',unit_mm,changed,error)
            call check_result(ut, ti, check_group, &
                'Out-of-range values are rejected atomically',.not.changed.and.len(error)>0.and. &
                document_undo_stamp(w%document)==before)
            call apply_parameter_edit(w,'delete',id,'','','number',unit_mm,changed,error)
            call check_result(ut, ti, check_group, &
                'Used material parameters cannot be deleted',.not.changed.and.len(error)>0.and. &
                document_undo_stamp(w%document)==before)
            call invoke_command(w,undo_patch_command)
            call get_studio_material(scene,3,box,rgb,opacity,roughness=roughness,face=5)
            call check_result(ut, ti, check_group, 'Parameter Undo also restores the face finish',roughness==35)
            call check_result(ut, ti, check_group, &
                'The same Undo restores the field on the selected face',scene%library%items(slot)%texture==image)
            call invoke_command(w,redo_patch_command)
            call get_studio_material(scene,3,box,rgb,opacity,roughness=roughness,face=5)
            call check_result(ut, ti, check_group, 'Parameter Redo refreshes exactly the linked values',roughness==67)
            call check_result(ut, ti, check_group, &
                'One Redo restores the linked image and formula',scene%library%items(slot)%texture==updated.and. &
                m%formula%text()=='frac(Sheen*u)')
            call m%mode%setCurrentText('Links')
            call m%parameter%setCurrentIndex(0)
            call m%link%click()
            call check_result(ut, ti, check_group, &
                'Unlink preserves the current literal',m%field(4)%text()=='67'.and.m%field(4)%isEnabled())
            call m%mode%setCurrentIndex(1)
            call m%detach%click()
            call get_studio_material(scene,3,box,rgb,opacity,roughness=roughness,face=5)
            call check_result(ut, ti, check_group, 'Clearing a face restores its inherited value',roughness==-1)
            call m%mode%setCurrentIndex(1)
            call m%face%setCurrentIndex(0)
            call m%detach%click()
            call check_result(ut, ti, check_group, &
                'Detached material keeps its local finish',m%linked==0.and.m%field(3)%text()=='64')
            call m%reset%click()
        end associate
    end subroutine shared_material

    subroutine edit_texture(ut, ti, w, directory, f, box, slot)
        use forcad_studio_textures, only: texture_count,texture_storage
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        type(studio_t), target, intent(inout) :: w
        character(*), intent(in) :: directory
        type(frame_t), intent(in) :: f
        integer, intent(in) :: box
        integer,intent(in) :: slot
        type(QImage) :: image
        character(:),allocatable :: path
        integer(int64) :: before,revision,raster,backup
        integer :: top
        logical :: ok

        path=directory//'material.png'
        ! Exercise the actual two-stage decode and backup worker on a large image.
        image=QImage(768,512)
        call image%fill(QColor(48,126,185))
        if (.not. require_result(ut, ti, check_group, 'Prepare material image', &
            image%save(path))) return
        call image%delete()
        top=w%columns%y()
        before=document_undo_stamp(w%document)
        associate(m=>w%material,scene=>w%document%scene)
            revision=scene%catalog(3)%entries(box)%revision
            call m%mode%setCurrentText('Texture')
            call QApplication_processEvents()
            call check_result(ut, ti, check_group, &
                'Texture controls fit the compact strip',m%pages(4)%isVisible().and.m%bar%width()<=800.and. &
                w%window%width()==800.and.w%columns%y()==top.and..not.m%projection%isEnabled())
            call import_workspace_texture(w,path)
            if(associated(m%job))call m%import_image%click()
            call settle_texture(ut, ti, w)
            call check_result(ut, ti, check_group, &
                'Cancelling image import leaves the library and Undo unchanged',texture_count(scene%textures)==0.and. &
                document_undo_stamp(w%document)==before)
            call import_workspace_texture(w,path)
            call m%mode%setCurrentIndex(1)
            call m%face%setCurrentIndex(0)
            call m%face%setCurrentIndex(5)
            call settle_texture(ut, ti, w)
            call check_result(ut, ti, check_group, &
                'Changing the face and back invalidates pending image import',texture_count(scene%textures)==0.and. &
                document_undo_stamp(w%document)==before)
            call m%mode%setCurrentText('Texture')
            image=QImage(2,2)
            call image%fill(QColor(192,96,60))
            if (.not. require_result(ut, ti, check_group, 'Prepare pending image', &
                image%save(directory//'pending.png'))) return
            call image%delete()
            call import_workspace_texture(w,path)
            call save_pending_texture(ut, ti, w, directory, slot)
            call check_result(ut, ti, check_group, &
                'A decoded image reaches the shared face material',texture_count(scene%textures)==1.and. &
                m%texture%currentIndex()==1.and.scene%library%items(slot)%texture==1.and.m%projection%isEnabled().and. &
                m%texture%x()+m%texture%width()<m%import_image%x().and.m%wrap%x()+m%wrap%width()<=m%pages(4)%width())
            call texture_storage(scene%textures,raster,backup)
            call check_result(ut, ti, check_group, &
                'Large import backup completes and leaves imports enabled', &
                m%import_image%isEnabled().and.raster>0.and.backup>0)
            call import_workspace_texture(w,directory//'pending.png')
            call invoke_command(w,undo_patch_command)
            ok=document_undo_stamp(w%document)==before.and.scene%library%items(slot)%texture==0.and.m%texture%currentIndex()==0
            call invoke_command(w,redo_patch_command)
            call settle_texture(ut, ti, w)
            call check_result(ut, ti, check_group, 'Undo and Redo restore texture and discard pending imports',ok.and. &
                scene%library%items(slot)%texture==1.and.texture_count(scene%textures)==1)
            before=document_undo_stamp(w%document)
            call import_workspace_texture(w,path)
            call settle_texture(ut, ti, w)
            call check_result(ut, ti, check_group, &
                'Repeating an import reuses pixels without a new edit',document_undo_stamp(w%document)==before.and. &
                texture_count(scene%textures)==1.and.m%texture%currentIndex()==1)
            call check_result(ut, ti, check_group, &
                'Surface UV needs no projection frame',m%projection%currentText()=='Surface UV'.and. &
                .not.m%texture_frame%isEnabled().and.scene%library%items(slot)%mapping%projection==projection_uv)
            call m%projection%setCurrentText('Planar')
            call QApplication_processEvents()
            call check_result(ut, ti, check_group, 'Compact texture row starts with world projection and frame', &
                m%texture_frame%isVisible().and.m%texture_frame%isEnabled().and.m%texture_frame%currentText()=='World'.and. &
                m%projection%x()+m%projection%width()<m%texture_frame%x().and. &
                m%texture_frame%x()+m%texture_frame%width()<m%wrap%x().and. &
                m%wrap%x()+m%wrap%width()<=m%pages(4)%width().and.m%bar%width()<=800.and.w%window%width()==800)
            call m%texture_frame%setCurrentText('Tilted')
            call m%wrap%setCurrentText('Clamp')
            associate(mapping=>scene%library%items(slot)%mapping)
                call check_result(ut, ti, check_group, &
                    'Planar projection captures the tilted working plane and clamp',mapping%projection==projection_planar.and. &
                    all(mapping%origin==f%origin).and.all(mapping%x==f%axes(:,1)).and.all(mapping%y==f%axes(:,2)).and. &
                    .not.mapping%repeat)
            end associate
            call m%mode%setCurrentText('Mapping')
            call QApplication_processEvents()
            call check_result(ut, ti, check_group, &
                'Mapping fits a single compact strip',m%pages(5)%isVisible().and.m%bar%width()<=800.and. &
                w%window%width()==800.and.w%columns%y()==top.and.m%mapping_label(1)%text()=='U (cm)'.and. &
                m%mapping_label(2)%text()=='V (cm)')
            before=document_undo_stamp(w%document)
            call m%mapping(1)%setText('0')
            call send_key(m%mapping(1),Qt_Key_Return)
            call check_result(ut, ti, check_group, &
                'Zero tile width restores the input without history',document_undo_stamp(w%document)==before.and. &
                m%mapping(1)%text()=='1')
            call m%mapping(1)%setText('2.5')
            call send_key(m%mapping(1),Qt_Key_Return)
            call m%mapping(4)%setText('-0.25')
            call send_key(m%mapping(4),Qt_Key_Return)
            before=document_undo_stamp(w%document)
            call m%mapping(5)%setText('45')
            call send_key(m%mapping(5),Qt_Key_Return)
            associate(mapping=>scene%library%items(slot)%mapping)
                ok=all(mapping%scale==[2.5_rk,1.0_rk]).and.all(mapping%offset==[0.0_rk,-0.25_rk]).and.mapping%angle==acos(-1.0_rk)/4
            end associate
            call invoke_command(w,undo_patch_command)
            call check_result(ut, ti, check_group, &
                'Mapping edits are independent and preserve geometry samples',ok.and.document_undo_stamp(w%document)==before.and. &
                m%mapping(5)%text()=='0'.and.m%mapping(1)%text()=='2.5'.and.scene%catalog(3)%entries(box)%revision==revision)
            call m%mode%setCurrentText('Texture')
            call edit_projections(ut, ti, w, f, slot)
            call edit_surface_detail(ut, ti, w, slot)
            call m%texture%setCurrentIndex(0)
            call check_result(ut, ti, check_group, 'Removing an image disables maps and keeps optics and strengths', &
                all(scene%library%items(slot)%detail%channel==0).and.scene%library%items(slot)%detail%albedo.and. &
                scene%library%items(slot)%detail%clearcoat==0.25_rk.and.scene%library%items(slot)%detail%strength(1)==0.5_rk)
            call m%texture%setCurrentIndex(1)
            call check_result(ut, ti, check_group, &
                'Cleared images remain reusable with default UV projection',scene%library%items(slot)%texture==1.and. &
                m%projection%currentIndex()==0.and.m%wrap%currentText()=='Repeat'.and.texture_count(scene%textures)==1)
            call m%texture%setCurrentIndex(0)
            call m%mode%setCurrentIndex(1)
        end associate
    end subroutine edit_texture

    subroutine edit_surface_detail(ut, ti, w, slot)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        type(studio_t), target, intent(inout) :: w
        integer,intent(in) :: slot
        integer(int64) :: before
        integer :: top
        logical :: restored

        top=w%columns%y()
        associate(m=>w%material,scene=>w%document%scene)
            call m%mode%setCurrentText('Detail')
            call m%detail_property%setCurrentText('Clearcoat')
            call m%detail_value%setText('25')
            call send_key(m%detail_value,Qt_Key_Return)
            call check_result(ut, ti, check_group, &
                'Optical properties use percent without a channel selector',m%detail_label%text()=='Amount %'.and. &
                .not.m%detail_channel%isVisible().and.scene%library%items(slot)%detail%clearcoat==0.25_rk)
            call m%detail_property%setCurrentText('Roughness map')
            call QApplication_processEvents()
            call check_result(ut, ti, check_group, &
                'The map controls fit one compact row',m%pages(11)%isVisible().and.m%bar%width()<=800.and. &
                w%window%width()==800.and.w%columns%y()==top.and.m%detail_channel%count()==5.and. &
                m%albedo%x()+m%albedo%width()<=m%pages(11)%width())
            call m%detail_channel%setCurrentText('Green')
            call m%albedo%click()
            before=document_undo_stamp(w%document)
            call m%detail_value%setText('-1')
            call send_key(m%detail_value,Qt_Key_Return)
            call check_result(ut, ti, check_group, 'An invalid scale restores the displayed value without history', &
                m%detail_value%text()=='1'.and.document_undo_stamp(w%document)==before)
            call m%detail_value%setText('0.5')
            call send_key(m%detail_value,Qt_Key_Return)
            call invoke_command(w,undo_patch_command)
            restored=m%detail_value%text()=='1'.and.document_undo_stamp(w%document)==before
            call invoke_command(w,redo_patch_command)
            call check_result(ut, ti, check_group, &
                'Undo and Redo preserve channel and texture color selections',restored.and. &
                m%detail_value%text()=='0.5'.and.m%detail_channel%currentText()=='Green'.and..not.m%albedo%isChecked().and. &
                scene%library%items(slot)%detail%channel(1)==2.and..not.scene%library%items(slot)%detail%albedo)
            call m%detail_property%setCurrentText('Normal map')
            call m%detail_channel%setCurrentText('RGB')
            call check_result(ut, ti, check_group, 'Normal accepts only Off and RGB',m%detail_channel%count()==2.and. &
                scene%library%items(slot)%detail%channel(6)==5)
            call m%mode%setCurrentText('Links')
            call m%channel%setCurrentText('Normal scale')
            call m%parameter%setCurrentText('SurfaceFinish')
            call m%link%click()
            call m%mode%setCurrentText('Detail')
            call check_result(ut, ti, check_group, 'Linked map scale shows the value and locks only the number', &
                .not.m%detail_value%isEnabled().and.m%detail_value%text()=='35'.and.m%detail_channel%isEnabled().and. &
                scene%library%items(slot)%detail%strength(6)==35)
            call m%mode%setCurrentText('Links')
            call m%parameter%setCurrentIndex(0)
            call m%link%click()
            call m%mode%setCurrentText('Texture')
        end associate
    end subroutine edit_surface_detail

    subroutine edit_texture_field(ut, ti, w, box, slot)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        type(studio_t), target, intent(inout) :: w
        integer, intent(in) :: box
        integer,intent(in) :: slot
        integer(int64) :: before,revision
        integer :: id
        character(*),parameter :: formula='(u + v) / 2'

        before=document_undo_stamp(w%document)
        associate(m=>w%material,scene=>w%document%scene)
            revision=scene%catalog(3)%entries(box)%revision
            call m%mode%setCurrentText('Field')
            call QApplication_processEvents()
            call QApplication_processEvents()
            call check_result(ut, ti, check_group, &
                'A named material accepts a field without a prior image',scene%library%items(slot)%texture==0.and. &
                m%formula%isVisible().and.m%formula%text()==''.and.w%window%width()==800.and. &
                m%formula%x()+m%formula%width()<=m%pages(6)%width())
            call m%field_pixels%setText('64')
            call m%formula%setText(formula)
            call send_key(m%formula,Qt_Key_Return)
            id=scene%library%items(slot)%texture
            call check_result(ut, ti, check_group, &
                'Field formula stays visible when mapping becomes available',id>0.and. &
                scene%library%items(slot)%field==formula.and.m%mode%currentText()=='Field'.and.m%formula%text()==formula.and. &
                m%field_pixels%text()=='64'.and.all(shape(scene%textures%items(id)%pixels)==[64,64]))
            call invoke_command(w,undo_patch_command)
            call check_result(ut, ti, check_group, &
                'One Undo removes a field and keeps the editor open',document_undo_stamp(w%document)==before.and. &
                m%mode%currentText()=='Field'.and.m%formula%text()==''.and.scene%library%items(slot)%texture==0)
            call invoke_command(w,redo_patch_command)
            before=document_undo_stamp(w%document)
            call m%formula%setText('u / 0')
            call send_key(m%formula,Qt_Key_Return)
            call check_result(ut, ti, check_group, &
                'Invalid formulas preserve the previous field and image',m%formula%text()==formula.and. &
                scene%library%items(slot)%texture==id.and.document_undo_stamp(w%document)==before)
            call m%mode%setCurrentText('Mapping')
            call m%mapping(1)%setText('0.25')
            call send_key(m%mapping(1),Qt_Key_Return)
            call m%mode%setCurrentText('Field')
            call m%formula%setText('u * v')
            call send_key(m%formula,Qt_Key_Return)
            call check_result(ut, ti, check_group, &
                'Editing a field preserves placement and geometry samples',scene%library%items(slot)%field=='u * v'.and. &
                scene%library%items(slot)%mapping%scale(1)==0.25_rk.and.scene%catalog(3)%entries(box)%revision==revision)
            call m%formula%clear()
            call send_key(m%formula,Qt_Key_Return)
            call check_result(ut, ti, check_group, &
                'Clearing a field removes its texture and keeps the same page',m%mode%currentText()=='Field'.and. &
                scene%library%items(slot)%texture==0.and.scene%library%items(slot)%field=='')

            before=document_undo_stamp(w%document)
            call m%field_space%setCurrentText('Volume UVW')
            call check_result(ut, ti, check_group, 'Choosing empty field coordinates keeps the document unchanged', &
                document_undo_stamp(w%document)==before.and.m%field_space%currentIndex()==1)
            call m%field_pixels%setText('32')
            call m%formula%setText('(u+v+w)/3')
            call send_key(m%formula,Qt_Key_Return)
            call QApplication_processEvents()
            id=scene%library%items(slot)%texture
            call check_result(ut, ti, check_group, &
                'Compact editor assigns a volume field to a shared material',id>0.and. &
                scene%library%items(slot)%mapping%projection==projection_uvw.and.m%mode%currentText()=='Field'.and. &
                m%formula%text()=='(u+v+w)/3'.and.m%bar%width()<=800.and.w%window%width()==800.and. &
                all(shape(scene%textures%items(id)%pixels)==[192,32]).and. &
                m%formula%x()+m%formula%width()<=m%pages(6)%width())
            call m%mode%setCurrentText('Texture')
            call check_result(ut, ti, check_group, &
                'UVW has no tile placement, wrapping or frame controls',m%mode%count()==6.and. &
                m%projection%currentText()=='Volume UVW'.and..not.m%projection%isEnabled().and. &
                .not.m%texture_frame%isVisible().and..not.m%wrap%isVisible())
            call m%mode%setCurrentText('Field')
            call invoke_command(w,undo_patch_command)
            call check_result(ut, ti, check_group, &
                'One Undo clears the volume field and restores tile entry',document_undo_stamp(w%document)==before.and. &
                m%field_space%currentIndex()==0.and.m%formula%text()=='')
            call invoke_command(w,redo_patch_command)
            before=document_undo_stamp(w%document)
            call m%field_space%setCurrentIndex(0)
            call check_result(ut, ti, check_group, 'Missing tile input preserves the volume formula and selection', &
                document_undo_stamp(w%document)==before.and.m%field_space%currentIndex()==1.and. &
                m%formula%text()=='(u+v+w)/3'.and.scene%library%items(slot)%texture==id)
            call m%formula%setText(formula)
            call send_key(m%formula,Qt_Key_Return)
            call m%field_space%setCurrentIndex(0)
            call m%mode%setCurrentText('Texture')
            call check_result(ut, ti, check_group, &
                'Returning to a tile restores projection without resampling', &
                m%mode%count()==7.and.m%projection%currentText()=='Surface UV'.and.m%projection%isEnabled().and. &
                m%wrap%isVisible().and.scene%catalog(3)%entries(box)%revision==revision)
            call m%texture%setCurrentIndex(0)
            call m%mode%setCurrentIndex(1)
        end associate
    end subroutine edit_texture_field

    subroutine edit_projections(ut, ti, w, f, slot)
        use forcad_studio_coordinate_frames, only: frame_collection
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        type(studio_t), target, intent(inout) :: w
        type(frame_t), intent(in) :: f
        integer,intent(in) :: slot
        type(frame_collection) :: saved
        type(frame_t) :: named
        integer(int64) :: before
        logical :: ok

        associate(m=>w%material,scene=>w%document%scene)
            before=document_undo_stamp(w%document)
            call m%projection%setCurrentText('Cylindrical')
            associate(mapping=>scene%library%items(slot)%mapping)
                ok=mapping%projection==projection_cylindrical.and.all(mapping%origin==f%origin).and. &
                    all(mapping%scale==[2.5_rk,1.0_rk]).and.mapping%offset(2)==-0.25_rk.and..not.mapping%repeat
            end associate
            call invoke_command(w,undo_patch_command)
            call check_result(ut, ti, check_group, &
                'One Undo restores planar placement after changing projection',ok.and.document_undo_stamp(w%document)==before.and. &
                m%projection%currentText()=='Planar'.and.m%texture_frame%currentText()=='Tilted')
            call invoke_command(w,redo_patch_command)
            call m%mode%setCurrentText('Mapping')
            call check_result(ut, ti, check_group, &
                'Cylindrical tiles use turns and model lengths',m%mapping_label(1)%text()=='U turns'.and. &
                m%mapping_label(2)%text()=='V (cm)'.and. &
                index(status_hint_text(m%mapping(1)),'turns')>0.and.index(status_hint_text(m%mapping(2)),'(cm)')>0)
            call m%mode%setCurrentText('Texture')
            call m%projection%setCurrentText('Spherical')
            call m%mode%setCurrentText('Mapping')
            ! Deliver the page change and the resulting parent layout request.
            call QApplication_processEvents()
            call QApplication_processEvents()
            call check_result(ut, ti, check_group, 'Spherical tiles span turns and pole-to-pole fractions in one row', &
                scene%library%items(slot)%mapping%projection==projection_spherical.and.m%mapping_label(1)%text()=='U turns'.and. &
                index(status_hint_text(m%mapping(2)),'pole to pole')>0.and.w%window%width()==800.and. &
                m%mapping(5)%x()+m%mapping(5)%width()<=m%pages(5)%width())
            saved=w%document%frames
            named=f
            named%origin(1)=12
            if (.not. require_result(ut, ti, check_group, 'Texture frame name fixture', &
                w%document%frames%append('Patch local',named))) return
            call m%mode%setCurrentText('Texture')
            before=document_undo_stamp(w%document)
            call m%texture_frame%setCurrentText('Patch local')
            associate(mapping=>scene%library%items(slot)%mapping)
                call check_result(ut, ti, check_group, &
                    'Patch local keeps tile settings and clears the captured frame',mapping%patch_local.and. &
                    all(mapping%origin==0).and.mapping%scale(1)==2.5_rk.and.mapping%offset(2)==-0.25_rk.and. &
                    m%texture_frame%currentText()=='Patch local'.and.w%window%width()==800)
            end associate
            call invoke_command(w,undo_patch_command)
            call check_result(ut, ti, check_group, &
                'Undo restores the tilted texture frame in one edit',document_undo_stamp(w%document)==before.and. &
                .not.scene%library%items(slot)%mapping%patch_local.and.m%texture_frame%currentText()=='Tilted')
            call invoke_command(w,redo_patch_command)
            call m%texture_frame%setCurrentIndex(w%document%frames%count())
            call check_result(ut, ti, check_group, 'A frame named Patch local differs from patch attachment', &
                .not.scene%library%items(slot)%mapping%patch_local.and.m%texture_frame%currentText()/='Patch local'.and. &
                all(scene%library%items(slot)%mapping%origin==named%origin))
            call m%texture_frame%setCurrentText('Tilted')
            call m%mode%setCurrentText('Mapping')
            w%document%frames=frame_collection()
            call m%mode%setCurrentText('Texture')
            call m%projection%setCurrentText('Box')
            call m%wrap%setCurrentText('Repeat')
            associate(mapping=>scene%library%items(slot)%mapping)
                call check_result(ut, ti, check_group, &
                    'Box projection and wrapping preserve a deleted frame',mapping%projection==projection_box.and. &
                    mapping%repeat.and.m%texture_frame%currentText()=='Stored'.and.all(mapping%origin==f%origin).and. &
                    all(mapping%x==f%axes(:,1)).and.all(mapping%y==f%axes(:,2)))
            end associate
            call m%projection%setCurrentText('Triplanar')
            before=document_undo_stamp(w%document)
            call m%texture_frame%setCurrentText('World')
            associate(mapping=>scene%library%items(slot)%mapping)
                ok=mapping%projection==projection_triplanar.and.all(mapping%origin==0).and.m%texture_frame%currentText()=='World'
            end associate
            call invoke_command(w,undo_patch_command)
            call check_result(ut, ti, check_group, &
                'One Undo restores the stored triplanar frame',ok.and.document_undo_stamp(w%document)==before.and. &
                all(scene%library%items(slot)%mapping%origin==f%origin).and.m%texture_frame%currentText()=='Stored')
            call m%texture_frame%setCurrentText('Patch local')
            w%document%frames=saved
            call m%projection%setCurrentText('Surface UV')
            call check_result(ut, ti, check_group, &
                'Returning to Surface UV disables frame selection',.not.m%texture_frame%isEnabled().and. &
                .not.scene%library%items(slot)%mapping%patch_local.and. &
                m%texture_frame%currentText()=='World'.and.all(scene%library%items(slot)%mapping%origin==0))
        end associate
    end subroutine edit_projections

    subroutine save_pending_texture(ut, ti, w, directory, slot)
        use forcad_studio_project_file, only: open_project_document
        use forcad_studio_textures, only: texture_count, texture_dimensions
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        type(studio_t), target, intent(inout) :: w
        character(*), intent(in) :: directory
        integer,intent(in) :: slot
        type(studio_document_t) :: saved
        character(:),allocatable :: path,error
        integer(int64) :: before
        logical :: ok

        path=directory//'saving-texture.fcad'
        before=document_undo_stamp(w%document)
        ! No event delivery yet. The initial import still belongs to the worker.
        call save_workspace_project(w,path,error)
        if(len(error)==0)call open_project_document(saved,path,error)
        call check_result(ut, ti, check_group, &
            'Save leaves unpublished imports with the worker',len(error)==0.and.associated(w%material%job).and. &
            texture_count(saved%scene%textures)==0.and.document_undo_stamp(w%document)==before)
        call settle_texture(ut, ti, w, stop_at_backup=.true.)
        if (.not. require_result(ut, ti, check_group, 'Verify pending texture compression', &
            associated(w%material%job))) return
        before=document_undo_stamp(w%document)
        call save_workspace_project(w,path,error)
        ok=len(error)==0.and..not.associated(w%material%job).and..not.w%project_io_busy.and.w%window%isEnabled()
        call check_result(ut, ti, check_group, &
            'Save collects the backup and keeps history and UI responsive', &
            ok.and.document_undo_stamp(w%document)==before)
        if(len(error)==0)call open_project_document(saved,path,error)
        ok=len(error)==0.and.texture_count(saved%scene%textures)==1
        if(ok)ok=saved%scene%library%items(slot)%texture==1.and.all(texture_dimensions(saved%scene%textures,1)==[768,512])
        if(ok)ok=all(saved%scene%textures%items(1)%pixels==w%document%scene%textures%items(1)%pixels)
        call check_result(ut, ti, check_group, &
            'Reopening restores the published texture and material link',ok)

        call import_workspace_texture(w,directory//'pending.png')
        if (.not. require_result(ut, ti, check_group, 'Verify a cancellable import', &
            associated(w%material%job))) return
        call w%material%import_image%click()
        call save_workspace_project(w,path,error)
        call settle_texture(ut, ti, w)
        if(len(error)==0)call open_project_document(saved,path,error)
        ok=len(error)==0.and.texture_count(saved%scene%textures)==1.and.texture_count(w%document%scene%textures)==1
        if(ok)ok=saved%scene%library%items(slot)%texture==1.and.document_undo_stamp(w%document)==before
        call check_result(ut, ti, check_group, &
            'Cancel then save keeps the earlier link without history',ok)
    end subroutine save_pending_texture

    subroutine settle_texture(ut, ti, w, stop_at_backup)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        type(studio_t), target, intent(inout) :: w
        logical,optional,intent(in) :: stop_at_backup
        integer :: i
        do i=1,400
            call QApplication_processEvents()
            if(.not.associated(w%material%job))return
            if(present(stop_at_backup))then
                if(stop_at_backup.and.w%material%job%compressing)return
            end if
            call QThread_msleep(5)
        end do
        call fail_case(ut, ti, check_group, 'Texture import did not finish')
        return
    end subroutine settle_texture

    subroutine edit_ray_detail(ut, ti, w, slot)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        type(studio_t), target, intent(inout) :: w
        integer,intent(in) :: slot
        integer(int64) :: before
        integer :: top
        logical :: filtered

        top=w%columns%y()
        associate(m=>w%material,scene=>w%document%scene)
            call m%mode%setCurrentText('Detail')
            call m%detail_property%setCurrentText('Boundary')
            call m%detail_channel%setCurrentText('Closed volume')
            call QApplication_processEvents()
            call check_result(ut, ti, check_group, 'A whole volume accepts a closed boundary without a texture', &
                scene%library%items(slot)%detail%boundary==1.and..not.m%detail_value%isVisible().and. &
                m%detail_channel%isEnabled().and.w%columns%y()==top.and.w%window%width()==800)
            call m%detail_property%setCurrentText('Ray depth')
            call m%detail_channel%setCurrentText('8')
            call invoke_command(w,undo_patch_command)
            call check_result(ut, ti, check_group, &
                'Ray depth supports eight hits with independent Undo',m%detail_channel%count()==8.and. &
                m%detail_channel%currentText()=='2'.and.scene%library%items(slot)%detail%boundary==1)
            call m%detail_property%setCurrentText('IOR')
            before=document_undo_stamp(w%document)
            call m%detail_value%setText('4.1')
            call send_key(m%detail_value,Qt_Key_Return)
            call check_result(ut, ti, check_group, &
                'An invalid refractive index restores the previous value',m%detail_label%text()=='Index'.and. &
                m%detail_value%text()=='1.5'.and.document_undo_stamp(w%document)==before)
            call m%detail_property%setCurrentText('Absorption')
            call m%mode%setCurrentText('Links')
            call m%channel%setCurrentText('Absorption')
            call m%parameter%setCurrentText('SurfaceFinish')
            filtered=m%parameter%currentText()=='Literal'
            call m%parameter%setCurrentText('TintPath')
            call m%link%click()
            call m%mode%setCurrentText('Detail')
            call check_result(ut, ti, check_group, &
                'Absorption shows a 25 mm Length link in model centimetres',filtered.and. &
                m%detail_label%text()=='Distance (cm)'.and..not.m%detail_value%isEnabled().and.m%detail_value%text()=='2.5')
            call invoke_command(w,undo_patch_command)
            call m%detail_property%setCurrentText('Transmission')
            call m%detail_value%setText('75')
            call send_key(m%detail_value,Qt_Key_Return)
            call check_result(ut, ti, check_group, &
                'Transmission uses percentage and leaves the opacity alone',m%detail_label%text()=='Amount %'.and. &
                scene%library%items(slot)%detail%transmission==0.75_rk.and.scene%library%items(slot)%value%opacity==255)
            call invoke_command(w,undo_patch_command)
            call invoke_command(w,undo_patch_command)
        end associate
    end subroutine edit_ray_detail

end module test_studio_material_widgets
