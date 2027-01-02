module test_studio_lighting_widgets
    use test_studio_checks, only: check_result, require_result
    use forcad_studio_commands, only: color_command, lighting_command, undo_patch_command, redo_patch_command, &
        clear_selection_command
    use forcad_studio_state, only: studio_t
    use qt, only: QToolButton, QImage, QColor, QApplication_processEvents, Qt_Key_Return, QThread_msleep
    use forcad_studio_edit_history, only: document_undo_stamp
    use forcad_studio_ui, only: invoke_command, set_workspace_lighting
    use forcad_studio_materials, only: same_light
    use forunittest, only: unit_tests
    use, intrinsic :: iso_fortran_env, only: int64
    use forcad_studio_viewport_camera, only: settle_camera_frame
    use forcad_render, only: render_settings, light_spot, light_rectangle, light_disk, transfer_linear, &
        transfer_srgb
    use forcad_core, only: rk, frame_t => frame
    use forcad_studio_status_hints, only: status_hint_text
    use test_studio_widget_fixtures, only: send_key, select_patch, wait_for_paint
    implicit none(type, external)
    private

    public :: edit_sources, edit_lighting

    character(*), parameter :: check_group = 'studio_lighting_widgets'
    real(rk), parameter :: tol = 1.0e-8_rk

contains

    subroutine edit_sources(ut, ti, w, directory, box)
        use forcad_studio_lights, only: light_count,light_id
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        type(studio_t), target, intent(inout) :: w
        character(*), intent(in) :: directory
        integer, intent(in) :: box
        type(QToolButton) :: button
        integer(int64) :: before,revision
        integer :: id
        logical :: ok

        call invoke_command(w,clear_selection_command)
        before=document_undo_stamp(w%document)
        revision=w%document%scene%catalog(3)%entries(box)%revision
        call w%command_ribbon%findChild('studioLightingButton',button)
        call button%click()
        call QApplication_processEvents()
        associate(m=>w%material,lights=>w%document%scene%lights)
            call check_result(ut, ti, check_group, &
                'Lighting opens an empty source list without a selection or edit',m%lighting.and.m%pages(7)%isVisible().and. &
                m%source_add%isEnabled().and.light_count(lights)==0.and.document_undo_stamp(w%document)==before)
            call m%source_kind%setCurrentText('Spot')
            call m%source_add%click()
            call QApplication_processEvents()
            id=m%source_id
            if (.not. require_result(ut, ti, check_group, 'Create a light', &
                id > 0)) return
            call check_result(ut, ti, check_group, 'The source row fits 800 px and inserts one spot',w%window%width()==800.and. &
                m%source_name%x()+m%source_name%width()<=m%pages(7)%width().and.light_count(lights)==1.and. &
                lights%items(id)%value%kind==light_spot.and.document_undo_stamp(w%document)/=before)
            call m%source_name%setText('Back light')
            call send_key(m%source_name,Qt_Key_Return)
            call m%source_group%setCurrentText('Frame')
            call m%source_frame%setCurrentText('Camera')
            call m%source_group%setCurrentText('Position')
            call m%source_field(3)%setText('15')
            call send_key(m%source_field(3),Qt_Key_Return)
            call QApplication_processEvents()
            call check_result(ut, ti, check_group, &
                'Source position follows the selected frame',light_id(lights,'Back light')==id.and. &
                lights%items(id)%frame==-1.and.lights%items(id)%value%position(3)==15.and. &
                m%source_field(3)%x()+m%source_field(3)%width()<=m%pages(7)%width())
            call m%source_group%setCurrentText('Cone')
            before=document_undo_stamp(w%document)
            call m%source_field(2)%setText('91')
            call send_key(m%source_field(2),Qt_Key_Return)
            call check_result(ut, ti, check_group, &
                'Invalid spot cone restores the angle without an Undo',m%source_field(2)%text()=='30'.and. &
                document_undo_stamp(w%document)==before)
            call m%source_group%setCurrentText('Intensity')
            call m%source_field(1)%setText('=2*3')
            call send_key(m%source_field(1),Qt_Key_Return)
            call check_result(ut, ti, check_group, &
                'Spot intensity keeps the expression and candela unit',m%source_label(1)%text()=='cd'.and. &
                lights%items(id)%expression(14)=='2*3'.and.lights%items(id)%value%intensity==6)
            call invoke_command(w,undo_patch_command)
            ok=document_undo_stamp(w%document)==before.and.lights%items(id)%expression(14)==''
            call invoke_command(w,redo_patch_command)
            call check_result(ut, ti, check_group, &
                'Source expressions restore with one Undo and Redo',ok.and.m%source_field(1)%text()=='=2*3')
            call m%source_group%setCurrentText('Kelvin')
            call m%source_field(1)%setText('=3000+200')
            call send_key(m%source_field(1),Qt_Key_Return)
            before=document_undo_stamp(w%document)
            call m%source_group%setCurrentText('Linear RGB')
            call m%source_field(2)%setText('0.5')
            call send_key(m%source_field(2),Qt_Key_Return)
            ok=lights%items(id)%value%temperature==0.and.lights%items(id)%expression(13)==''.and. &
                lights%items(id)%value%color(2)==0.5_rk
            call invoke_command(w,undo_patch_command)
            call check_result(ut, ti, check_group, 'Editing RGB switches from Kelvin and Undo restores the formula',ok.and. &
                document_undo_stamp(w%document)==before.and.lights%items(id)%value%temperature==3200.and. &
                lights%items(id)%expression(13)=='3000+200'.and.lights%items(id)%value%color(2)==1)
            call m%source_visible%click()
            call m%source_add%click()
            call m%source_kind%setCurrentText('Rectangle')
            call m%source_group%setCurrentText('Size')
            call m%source_field(1)%setText('4')
            call send_key(m%source_field(1),Qt_Key_Return)
            call check_result(ut, ti, check_group, &
                'A rectangle changes independently of a hidden spot',light_count(lights)==2.and. &
                .not.lights%items(id)%value%visible.and.lights%items(m%source_id)%value%kind==light_rectangle.and. &
                lights%items(m%source_id)%value%width==4.and.m%source_field(2)%isVisible())
            call m%source_group%setCurrentText('Shadows')
            call m%source_shadows%click()
            call QApplication_processEvents()
            ok=allocated(w%display_cache%lights)
            if(ok)ok=allocated(w%display_cache%lights%shadows)
            if(ok)ok=w%display_cache%lights%shadows%index%bytes()>0
            call check_result(ut, ti, check_group, 'Enabling shadows builds the shared index for the visible model',ok)
            if (.not. require_result(ut, ti, check_group, 'Find shadow index', &
                ok)) return
            call check_shadow_worker(ut, ti, w)
            call check_light_navigation(ut, ti, w)
            call w%widgets%viewport_switch(3)%click()
            call QApplication_processEvents()
            ok=.not.w%display%render.and..not.allocated(w%display_cache%lights).and..not.allocated(w%radiance)
            call w%widgets%viewport_switch(3)%click()
            call QApplication_processEvents()
            call check_result(ut, ti, check_group, &
                'Render releases its light cache and restores the active editor', &
                ok.and.w%display%render.and.allocated(w%display_cache%lights).and.m%bar%isVisible())
            call check_viewport_capture(ut, ti, w, directory)
            call m%source_shadows%click()
            call QApplication_processEvents()
            ok=allocated(w%display_cache%lights)
            if(ok)ok=.not.allocated(w%display_cache%lights%shadows)
            call check_result(ut, ti, check_group, 'Disabling shadows releases the index while keeping the light',ok)
            call m%source_shadows%click()
            call check_result(ut, ti, check_group, &
                'Area light shadows and sample count fit the compact row',m%source_samples%isVisible().and. &
                m%source_samples%x()+m%source_samples%width()<=m%pages(7)%width().and.lights%items(m%source_id)%value%shadows)
            before=document_undo_stamp(w%document)
            call m%source_samples%setText('2.5')
            call send_key(m%source_samples,Qt_Key_Return)
            call check_result(ut, ti, check_group, 'Fractional shadow samples restore the last count without an edit', &
                document_undo_stamp(w%document)==before.and.m%source_samples%text()=='4')
            call m%source_samples%setText('12')
            call send_key(m%source_samples,Qt_Key_Return)
            ok=lights%items(m%source_id)%value%samples==12
            call invoke_command(w,undo_patch_command)
            call check_result(ut, ti, check_group, &
                'One Undo restores the previous sample count',ok.and.document_undo_stamp(w%document)==before.and. &
                m%source_samples%text()=='4'.and.m%source_shadows%isChecked())
            call m%source_group%setCurrentText('Cast by')
            call m%source_mask%setCurrentText('Surfaces + volumes')
            call m%source_group%setCurrentText('Receive on')
            call m%source_mask%setCurrentText('Meshes')
            call check_result(ut, ti, check_group, &
                'Cast and receive filters are independent',lights%items(m%source_id)%value%casters==3.and. &
                lights%items(m%source_id)%value%receivers==4)
            call m%source_group%setCurrentText('Tolerance')
            call m%source_field(1)%setText('=1/10')
            call send_key(m%source_field(1),Qt_Key_Return)
            call check_result(ut, ti, check_group, &
                'Shadow tolerance accepts a live expression',lights%items(m%source_id)%expression(20)=='1/10'.and. &
                abs(lights%items(m%source_id)%value%tolerance-0.1_rk)<1e-10_rk)
            call m%source_group%setCurrentText('Source')
            call m%source_kind%setCurrentText('Disk')
            call m%source_group%setCurrentText('Size')
            call check_result(ut, ti, check_group, &
                'Disk uses diameter without a second extent',lights%items(m%source_id)%value%kind==light_disk.and. &
                m%source_field(1)%text()=='4'.and..not.m%source_field(2)%isVisible())
            call m%source%setCurrentText('Back light')
            call m%source_remove%click()
            before=document_undo_stamp(w%document)
            ok=light_count(lights)==1.and.light_id(lights,'Back light')==0
            call m%source_remove%click()
            ok=ok.and.light_count(lights)==0
            call invoke_command(w,undo_patch_command)
            call check_result(ut, ti, check_group, &
                'Removing the last light is reversible without resampling',ok.and.light_count(lights)==1.and. &
                document_undo_stamp(w%document)==before.and.w%document%scene%catalog(3)%entries(box)%revision==revision)
            call invoke_command(w,redo_patch_command)
            before=document_undo_stamp(w%document)
            call m%mode%setCurrentText('Environment')
            call QApplication_processEvents()
            call check_result(ut, ti, check_group, &
                'Environment controls fit the compact row and open without edits',m%pages(10)%isVisible().and. &
                m%sky_flags(4)%isVisible().and.m%sky_flags(4)%x()+m%sky_flags(4)%width()<=m%pages(10)%width().and. &
                document_undo_stamp(w%document)==before)
            call m%sky_group%setCurrentText('Zenith')
            call m%sky_field(3)%setText('=1/2')
            call send_key(m%sky_field(3),Qt_Key_Return)
            call check_result(ut, ti, check_group, &
                'Linear sky blue accepts a parameter expression',lights%environment%expression(6)=='1/2'.and. &
                abs(lights%environment%value%zenith(3)-0.5_rk)<1e-10_rk.and.m%sky_field(3)%text()=='=1/2')
            call m%sky_group%setCurrentText('Sun disc')
            call m%sky_field(1)%setText('181')
            call send_key(m%sky_field(1),Qt_Key_Return)
            call check_result(ut, ti, check_group, &
                'An invalid solar diameter restores its prior value',m%sky_field(1)%text()=='0'.and. &
                lights%environment%value%solar_diameter==0)
            call m%sky_group%setCurrentText('Contributions')
            call m%sky_flags(3)%click()
            call m%sky_flags(1)%click()
            ok=lights%environment%value%enabled.and.lights%environment%value%diffuse.and. &
                .not.lights%environment%value%background.and..not.lights%environment%value%specular
            call invoke_command(w,undo_patch_command)
            ok=ok.and..not.m%sky_flags(1)%isChecked().and.m%sky_flags(3)%isChecked()
            call invoke_command(w,undo_patch_command)
            call invoke_command(w,undo_patch_command)
            call check_result(ut, ti, check_group, 'Independent contributions undo one change at a time',ok.and. &
                document_undo_stamp(w%document)==before.and.lights%environment%expression(6)=='')
        end associate
        call select_patch(w, box,3)
    end subroutine edit_sources

    subroutine check_shadow_worker(ut, ti, w)
        use forcad_studio_refinement, only: schedule_visibility,display_refinement_pending
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        type(studio_t), target, intent(inout) :: w
        integer :: i,count
        logical :: pending,ok

        ! Dispatch the same detached refit as a large scene, with a tiny
        ! model so the test has no dependence on timing or machine RAM.
        associate(cache=>w%display_cache%lights%shadows)
            count=cache%index%count()
            call cache%index%take_faces(cache%pending)
            cache%sources%document=-1
            cache%pending(1)%kind=0
        end associate
        call schedule_visibility(w)
        pending=display_refinement_pending(w).and..not.allocated(w%display_cache%lights%shadows)
        do i=1,500
            call QApplication_processEvents()
            if(.not.associated(w%display_cache%rays).and..not.w%display_cache%redraw_requested)exit
            call QThread_msleep(5)
        end do
        ok=allocated(w%display_cache%lights%shadows).and..not.associated(w%display_cache%rays)
        if(ok)then
            associate(cache=>w%display_cache%lights%shadows)
                ok=cache%index%count()==count.and.cache%sources%document==w%document%document_revision.and. &
                    .not.allocated(cache%error).and.w%display_cache%ray_bytes==0
            end associate
        end if
        call check_result(ut, ti, check_group, &
            'Detached shadow builds discard stale scenes and diagnostics',pending.and.ok)
    end subroutine check_shadow_worker

    subroutine check_light_navigation(ut, ti, w)
        use forcad_studio_refinement, only: display_refinement_pending,prepare_viewport_capture
        use forcad_studio_viewport_camera, only: settle_camera_frame
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        type(studio_t), target, intent(inout) :: w
        integer :: faces
        logical :: original,ok

        call prepare_viewport_capture(w)
        original=w%viewport_quality%auto_fps
        w%viewport_quality%auto_fps=.true.
        faces=w%display_cache%lights%shadows%index%count()
        call w%zoom_quality_timer%start(60000)
        call w%surface%update()
        call w%surface%repaint()
        ok=w%viewport_frame_is_preview.and.w%display_cache%lights%illumination%lights%receivers==0
        if(ok)ok=allocated(w%display_cache%lights%shadows)
        if(ok)ok=w%display_cache%lights%shadows%index%count()==faces
        call check_result(ut, ti, check_group, 'Auto FPS keeps the ray index and skips shadow rays during motion',ok)
        call w%zoom_quality_timer%stop()
        call settle_camera_frame(w)
        call prepare_viewport_capture(w)
        call check_result(ut, ti, check_group, 'Settling restores shadow receivers and keeps the project light', &
            .not.w%viewport_frame_is_preview.and.w%display_cache%lights%illumination%lights%receivers/=0.and. &
            w%document%scene%lights%items(w%material%source_id)%value%shadows)
        w%viewport_quality%auto_fps=original

        ! Stand in for a paused frame without relying on the speed of this CPU.
        allocate(w%display_cache%pass)
        w%display_cache%pass%layer=QImage(2,2)
        ok=display_refinement_pending(w)
        call w%surface%update()
        call prepare_viewport_capture(w)
        call check_result(ut, ti, check_group, 'Scene edits discard unfinished pixels before viewport capture', &
            ok.and..not.allocated(w%display_cache%pass).and..not.w%surface%boolProperty('studioSceneNeedsPaint'))
    end subroutine check_light_navigation

    subroutine check_viewport_capture(ut, ti, w, directory)
        use forcad_studio_live_viewport, only: save_viewport_image
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        type(studio_t), target, intent(inout) :: w
        character(*), intent(in) :: directory
        type(QImage) :: image
        type(QColor) :: pixel
        character(:),allocatable :: path
        logical :: ok

        call wait_for_paint(ut, ti, w)
        path=directory//'viewport-cache.png'
        call w%viewport_frame%fill(QColor(241,2,239))
        ok=save_viewport_image(w,path,240)
        if(ok)then
            image=QImage(path)
            pixel=image%pixelColor(image%width()/2,image%height()/2)
            ok=max(image%width(),image%height())==240.and.pixel%r==241.and.pixel%g==2.and.pixel%b==239
            call image%delete()
        end if
        call check_result(ut, ti, check_group, &
            'Assistant scales a settled viewport without rerendering',ok)
        call w%surface%update()
        ok=save_viewport_image(w,path,240)
        if(ok)then
            image=QImage(path)
            pixel=image%pixelColor(image%width()/2,image%height()/2)
            ok=pixel%r/=241.or.pixel%g/=2.or.pixel%b/=239
            call image%delete()
        end if
        call check_result(ut, ti, check_group, &
            'Queued edits invalidate Assistant capture before repaint',ok)
        call QApplication_processEvents()
    end subroutine check_viewport_capture

    subroutine edit_lighting(ut, ti, w, f, box)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        type(studio_t), target, intent(inout) :: w
        type(frame_t), intent(in) :: f
        integer, intent(in) :: box
        integer(int64) :: before,first,revision
        logical :: original

        before=document_undo_stamp(w%document)
        revision=w%document%scene%catalog(3)%entries(box)%revision
        associate(m=>w%material,light=>w%document%scene%light)
            call invoke_command(w,lighting_command)
            call m%mode%setCurrentText('Key light')
            call QApplication_processEvents()
            call check_result(ut, ti, check_group, &
                'Project lighting uses the same compact strip',m%light(1)%isVisible().and.m%reset_light%isVisible().and. &
                m%bar%height()<=w%tool_strip%height().and.m%bar%width()<=w%window%width())
            call m%light(1)%setText('-1.5')
            call send_key(m%light(1),Qt_Key_Return)
            first=document_undo_stamp(w%document)
            call check_result(ut, ti, check_group, &
                'Changing exposure commits one appearance edit',first/=before.and.abs(light%exposure+1.5_rk)<1e-10_rk)
            call m%light(1)%setText('-1.50')
            call send_key(m%light(1),Qt_Key_Return)
            call m%light(2)%setText('9')
            call send_key(m%light(2),Qt_Key_Return)
            call check_result(ut, ti, check_group, &
                'Unchanged exposure and invalid intensity leave history alone',document_undo_stamp(w%document)==first.and. &
                m%light(2)%text()=='1')
            call invoke_command(w,undo_patch_command)
            call check_result(ut, ti, check_group, &
                'Undo restores default lighting and the visible fields',same_light(light,render_settings()).and. &
                document_undo_stamp(w%document)==before.and.m%light(1)%text()=='0')
            call invoke_command(w,redo_patch_command)
            call check_result(ut, ti, check_group, &
                'Redo restores exposure without resampling the solid',m%light(1)%text()=='-1.5'.and. &
                w%document%scene%catalog(3)%entries(box)%revision==revision)
            call m%light(3)%setText('90')
            call send_key(m%light(3),Qt_Key_Return)
            call m%light(4)%setText('0')
            call send_key(m%light(4),Qt_Key_Return)
            call check_result(ut, ti, check_group, &
                'Azimuth and elevation aim the key to camera right',norm2(light%direction-[1,0,0])<1e-10_rk)
            first=document_undo_stamp(w%document)
            call m%light(4)%setText('91')
            call send_key(m%light(4),Qt_Key_Return)
            call check_result(ut, ti, check_group, &
                'Invalid elevation restores the input',m%light(4)%text()=='0'.and.document_undo_stamp(w%document)==first)
            call edit_point_light(ut, ti, w, f, box)
            call edit_display_output(ut, ti, w, box)
            call m%reset_light%click()
            call QApplication_processEvents()
            call QApplication_processEvents()
            call check_result(ut, ti, check_group, 'Returning to CAD releases the linear frame',.not.allocated(w%radiance))
            original=same_light(light,render_settings())
            call invoke_command(w,color_command)
            call check_result(ut, ti, check_group, &
                'Lighting reset leaves the assigned finish intact',original.and.m%field(3)%text()=='71')
        end associate
    end subroutine edit_lighting

    subroutine edit_display_output(ut, ti, w, box)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        type(studio_t), target, intent(inout) :: w
        integer, intent(in) :: box
        integer(int64) :: before,revision
        logical :: reused

        before=document_undo_stamp(w%document)
        revision=w%document%scene%catalog(3)%entries(box)%revision
        associate(m=>w%material,light=>w%document%scene%light)
            call m%mode%setCurrentText('Output')
            call wait_for_paint(ut, ti, w)
            call check_result(ut, ti, check_group, &
                'Compact output controls start in CAD mode',m%display_output%isVisible().and. &
                m%display_output%currentText()=='CAD'.and..not.m%light(9)%isEnabled().and.w%window%width()==800.and. &
                m%light(12)%x()+m%light(12)%width()<=m%pages(9)%width())
            call m%display_output%setCurrentText('HDR linear')
            call check_result(ut, ti, check_group, &
                'HDR output is opt-in and keeps the point light',light%hdr.and.light%transfer==transfer_linear.and. &
                light%point.and.light%range==20.and.m%light(9)%isEnabled().and.document_undo_stamp(w%document)/=before)
            call wait_for_paint(ut, ti, w)
            call check_result(ut, ti, check_group, 'An HDR frame is retained for output edits',allocated(w%radiance))
            call m%light(9)%setText('1.5')
            call send_key(m%light(9),Qt_Key_Return)
            call wait_for_paint(ut, ti, w)
            reused=.false.
            if(allocated(w%radiance))reused=w%radiance%reused
            call check_result(ut, ti, check_group, 'White balance reuses the visible linear frame',reused)
            call m%mode%setCurrentText('Sources')
            call m%source_kind%setCurrentText('Directional')
            call m%source_add%click()
            call wait_for_paint(ut, ti, w)
            reused=.true.
            if(allocated(w%radiance))reused=w%radiance%reused
            call check_result(ut, ti, check_group, &
                'Adding a project light invalidates cached HDR lighting',m%source_id>0.and..not.reused)
            call m%source_remove%click()
            call m%mode%setCurrentText('Output')
            before=document_undo_stamp(w%document)
            call m%light(12)%setText('0.45')
            call send_key(m%light(12),Qt_Key_Return)
            call check_result(ut, ti, check_group, &
                'White balance and compression edit independently',all(light%white_balance==[1.5_rk,1.0_rk,1.0_rk]).and. &
                abs(light%compression-0.45_rk)<tol.and.abs(light%exposure+1.5_rk)<tol)
            call invoke_command(w,undo_patch_command)
            call m%light(12)%setText('2')
            call send_key(m%light(12),Qt_Key_Return)
            call check_result(ut, ti, check_group, &
                'Undo and rejected compression preserve the last valid output',document_undo_stamp(w%document)==before.and. &
                m%light(12)%text()=='0'.and.light%white_balance(1)==1.5_rk)
            call m%display_output%setCurrentText('CAD')
            call m%display_output%setCurrentText('HDR sRGB')
            call m%mode%setCurrentText('Key light')
            call m%light(1)%setText('-2')
            call send_key(m%light(1),Qt_Key_Return)
            call check_result(ut, ti, check_group, &
                'Exposure keeps HDR settings without touching geometry',light%hdr.and.light%transfer==transfer_srgb.and. &
                light%white_balance(1)==1.5_rk.and.light%exposure==-2.and. &
                w%document%scene%catalog(3)%entries(box)%revision==revision)
            call wait_for_paint(ut, ti, w)
            call m%light(2)%setText('2')
            call send_key(m%light(2),Qt_Key_Return)
            call wait_for_paint(ut, ti, w)
            reused=.true.
            if(allocated(w%radiance))reused=w%radiance%reused
            call check_result(ut, ti, check_group, &
                'Changing the light intensity reshades the visible faces',light%intensity==2.and..not.reused)
        end associate
    end subroutine edit_display_output

    subroutine edit_point_light(ut, ti, w, f, box)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        type(studio_t), target, intent(inout) :: w
        type(frame_t), intent(in) :: f
        integer, intent(in) :: box
        integer(int64) :: before,revision
        real(rk) :: xyz(3)
        logical :: changed
        character(:),allocatable :: error

        before=document_undo_stamp(w%document)
        revision=w%document%scene%catalog(3)%entries(box)%revision
        associate(m=>w%material,light=>w%document%scene%light)
            call m%light_type%setCurrentText('Point')
            call QApplication_processEvents()
            call QApplication_processEvents()
            call check_result(ut, ti, check_group, &
                'Point light fits the same compact row with XYZ and range',light%point.and.w%window%width()==800.and. &
                m%light(5)%isVisible().and.m%light(8)%isVisible().and..not.m%light(3)%isVisible().and. &
                m%light(5)%intProperty('cursorPosition')==0.and.m%light(7)%intProperty('cursorPosition')==0.and. &
                m%reset_light%x()+m%reset_light%width()<=m%pages(8)%width().and.m%light(1)%text()=='-1.5')
            call invoke_command(w,undo_patch_command)
            call check_result(ut, ti, check_group, &
                'One Undo restores camera lighting and angles',document_undo_stamp(w%document)==before.and. &
                .not.light%point.and.m%light_type%currentText()=='Camera'.and.m%light(3)%text()=='90')
            call invoke_command(w,redo_patch_command)
            before=document_undo_stamp(w%document)
            xyz=f%point_to_local(light%position)
            xyz(3)=5
            call m%light(7)%setText('5')
            call send_key(m%light(7),Qt_Key_Return)
            call check_result(ut, ti, check_group, &
                'A point light uses the working frame and model unit',norm2(light%position-f%point_to_world(xyz))<tol.and. &
                m%light(7)%text()=='5'.and.index(status_hint_text(m%light(7)),'Tilted')>0.and. &
                index(status_hint_text(m%light(8)),'(cm)')>0)
            call invoke_command(w,undo_patch_command)
            call check_result(ut, ti, check_group, &
                'Point position is one edit',document_undo_stamp(w%document)==before.and.norm2(light%position)<tol)
            call invoke_command(w,redo_patch_command)
            call m%light(8)%setText('20')
            call send_key(m%light(8),Qt_Key_Return)
            before=document_undo_stamp(w%document)
            call m%light(8)%setText('0')
            call send_key(m%light(8),Qt_Key_Return)
            call check_result(ut, ti, check_group, &
                'Invalid range restores the previous value without a new edit',light%range==20.and. &
                m%light(8)%text()=='20'.and.document_undo_stamp(w%document)==before)
            call set_workspace_lighting(w,changed,error,direction=[1,0,0]*1.0_rk,position=xyz)
            call check_result(ut, ti, check_group, &
                'A mixed point and camera edit keeps the old light',len(error)>0.and..not.changed.and. &
                document_undo_stamp(w%document)==before.and.light%point.and. &
                w%document%scene%catalog(3)%entries(box)%revision==revision)
        end associate
    end subroutine edit_point_light

end module test_studio_lighting_widgets
