module forcad_studio_quality_controls
    use qt, only: QWidget,QToolButton,QPushButton,QLabel,QHBoxLayout,QVBoxLayout,QCheckBox,QComboBox, &
        QLineEdit,QRegularExpressionValidator,QShortcut,Qt_WidgetWithChildrenShortcut
    use forcad_render, only: raster_sample_counts
    use forcad_studio_sampling_policy, only: quality_settings_t
    use forcad_studio_commands, only: view_ribbon_tab
    use forcad_studio_state, only: studio_t,sync_tool_row,dp
    use forcad_studio_tool_style, only: tool_row,tool_field,exit_quality
    use forcad_studio_parameter_editor, only: parameter_number_pattern,parse_parameter_number
    use forcad_studio_labels, only: number_text,integer_text
    use forcad_studio_status_hints, only: set_status_hint
    use forcad_studio_icons, only: line_icon,icon_quality,icon_auto_fps
    use forcad_studio_signals, only: connect_notification
    implicit none(type,external)
    private
    public :: build_quality_controls,build_quality_bar,open_sampling,set_viewport_quality,sync_quality_controls,toggle_auto_fps

contains

    subroutine build_quality_controls(s,group,column,style_tile)
        type(studio_t),intent(inout),target :: s
        type(QWidget),intent(in) :: group
        type(QVBoxLayout),intent(inout) :: column
        interface
            subroutine style_tile(button,stacked)
                import QToolButton
                implicit none(type,external)
                type(QToolButton),intent(inout) :: button
                logical,intent(in),optional :: stacked
            end subroutine
        end interface

        associate(c=>s%widgets%ribbon)
            c%quality_button=QToolButton(group)
            call c%quality_button%setObjectName('studioQualitySettings')
            call c%quality_button%setAccessibleName('Viewport quality settings')
            call c%quality_button%setCheckable(.true.)
            call c%quality_button%setIcon(line_icon(icon_quality))
            call c%quality_button%setText('Sampling')
            call style_tile(c%quality_button,.true.)
            call set_status_hint(c%quality_button,'Set display sampling, antialiasing and the navigation frame rate.')
            call c%quality_button%clicked%connect(toggle_bar,s)
            call column%addWidget(c%quality_button)
            c%auto_fps=QToolButton(group)
            call c%auto_fps%setObjectName('studioAutoFPS')
            call c%auto_fps%setText('Auto FPS')
            call c%auto_fps%setAccessibleName('Auto FPS')
            call c%auto_fps%setIcon(line_icon(icon_auto_fps))
            call c%auto_fps%setCheckable(.true.)
            call style_tile(c%auto_fps,.true.)
            call set_status_hint(c%auto_fps,'Adjust detail during orbit, pan and zoom to approach the target FPS. Restore full quality at rest.')
            call c%auto_fps%clicked%connect(auto_fps_clicked,s)
            call column%addWidget(c%auto_fps)
        end associate
    end subroutine build_quality_controls

    subroutine build_quality_bar(s,stack,page)
        type(studio_t),intent(inout),target :: s
        type(QVBoxLayout),intent(inout) :: stack
        type(QWidget),intent(in) :: page
        type(QHBoxLayout) :: row
        type(QPushButton) :: close_button
        type(QShortcut) :: escape

        associate(c=>s%widgets%ribbon)
            c%quality_bar=QWidget(page)
            call c%quality_bar%setObjectName('studioQualityBar')
            call c%quality_bar%setProperty('liveTool',.true.)
            row=QHBoxLayout(c%quality_bar)
            call tool_row(row)
            c%quality_validator=QRegularExpressionValidator(parameter_number_pattern,c%quality_bar)
            call add_field(c%spacing,'Spacing','Target spacing for the base display grid in pixels · Smaller values retain more detail')
            c%adaptive=QCheckBox('Adaptive',c%quality_bar)
            call c%adaptive%setObjectName('studioQualityAdaptive')
            call set_status_hint(c%adaptive,'Refine curved geometry as it grows on screen')
            call row%addWidget(c%adaptive)
            call row%addSpacing(4)
            call add_field(c%tolerance,'Tolerance','Target display error in pixels · Smaller values refine curved areas more')
            call add_field(c%refinement_mib,'Budget','Adaptive grid budget in MiB · 0 uses available memory','MiB')
            call add_aa(c%antialiasing,'Samples','AA','Geometry and mesh')
            call add_aa(c%render_aa,'RenderSamples','Render AA','Render')
            call add_field(c%target_fps,'Target','Target frames per second during navigation with Auto FPS enabled','fps')
            call row%addStretch()
            close_button=QPushButton('',c%quality_bar)
            call close_button%setObjectName('studioQualityClose')
            call close_button%setAccessibleName('Close quality settings')
            call set_status_hint(close_button,'Close quality settings · Esc')
            call s%strip%add_exit(close_button,exit_quality)
            call stack%addWidget(c%quality_bar)
            call sync_quality_controls(s)
            call c%adaptive%clicked%connect(edit_quality,s)
            call connect_notification(c%antialiasing%currentIndexChanged,edit_quality,s)
            call connect_notification(c%render_aa%currentIndexChanged,edit_quality,s)
            call close_button%clicked%connect(close_bar,s)
            escape=QShortcut('Esc',c%quality_bar)
            call escape%setContext(Qt_WidgetWithChildrenShortcut)
            call escape%activated%connect(close_bar,s)
        end associate

    contains
        subroutine add_aa(combo,name,label,mode)
            type(QComboBox),intent(out) :: combo
            character(*),intent(in) :: name,label,mode
            integer :: i

            combo=QComboBox(s%widgets%ribbon%quality_bar)
            call combo%setObjectName('studioQuality'//name)
            call combo%setAccessibleName(mode//' antialiasing samples per pixel')
            call set_status_hint(combo,mode//' samples per pixel · Higher values smooth edges and take longer')
            do i=1,size(raster_sample_counts)
                call combo%addItem(integer_text(raster_sample_counts(i))//'×')
            end do
            call row%addWidget(QLabel(label))
            call combo%setFixedWidth(66)
            call row%addWidget(combo)
        end subroutine

        subroutine add_field(field,name,hint,unit)
            type(QLineEdit),intent(out) :: field
            character(*),intent(in) :: name,hint
            character(*),intent(in),optional :: unit
            character(:),allocatable :: suffix
            suffix='px'
            if(present(unit))suffix=unit
            call row%addWidget(QLabel(name))
            field=QLineEdit(parent=s%widgets%ribbon%quality_bar)
            call field%setObjectName('studioQuality'//name)
            call field%setAccessibleName(name//' in '//suffix)
            call set_status_hint(field,hint)
            call tool_field(field)
            call row%addWidget(field,1)
            call row%addWidget(QLabel(suffix))
            call connect_notification(field%textChanged,edit_quality,s)
            call field%editingFinished%connect(finish_quality,s)
        end subroutine add_field
    end subroutine build_quality_bar

    subroutine toggle_bar(data)
        class(*),intent(inout),optional :: data
        select type(s=>data)
        type is(studio_t)
            call open_sampling(s,s%widgets%ribbon%quality_button%isChecked())
        end select
    end subroutine toggle_bar

    subroutine open_sampling(s,show)
        type(studio_t),intent(inout) :: s
        logical,intent(in) :: show

        if(show)call s%widgets%ribbon_tabs%setCurrentIndex(view_ribbon_tab)
        call s%widgets%ribbon%quality_button%setChecked(show)
        call sync_quality_controls(s)
        call sync_tool_row(s)
        if(show)call s%widgets%ribbon%spacing%setFocus()
    end subroutine open_sampling

    subroutine close_bar(data)
        class(*),intent(inout),optional :: data
        select type(s=>data)
        type is(studio_t)
            call s%widgets%ribbon%quality_button%setChecked(.false.)
            call sync_tool_row(s)
            call s%widgets%ribbon%quality_button%setFocus()
        end select
    end subroutine close_bar

    subroutine auto_fps_clicked(data)
        class(*),intent(inout),optional :: data
        select type(s=>data)
        type is(studio_t)
            call toggle_auto_fps(s)
        end select
    end subroutine

    subroutine toggle_auto_fps(s)
        type(studio_t),intent(inout) :: s
        type(quality_settings_t) :: options

        options=s%viewport_quality
        options%auto_fps=.not.options%auto_fps
        call set_viewport_quality(s,options)
    end subroutine

    logical function read_quality(s,options) result(valid)
        type(studio_t),intent(in) :: s
        type(quality_settings_t),intent(out) :: options
        integer :: index,render_index,io
        character(:),allocatable :: budget

        valid=.false.
        associate(c=>s%widgets%ribbon)
            if(.not.parse_parameter_number(c%quality_validator,c%spacing%text(),options%spacing))return
            if(.not.parse_parameter_number(c%quality_validator,c%tolerance%text(),options%tolerance))return
            if(.not.parse_parameter_number(c%quality_validator,c%target_fps%text(),options%target_fps))return
            budget=trim(c%refinement_mib%text())
            if(len(budget)==0.or.verify(budget,'0123456789')/=0)return
            read(budget,*,iostat=io)options%refinement_mib
            if(io/=0)return
            index=c%antialiasing%currentIndex()+1
            render_index=c%render_aa%currentIndex()+1
            if(min(index,render_index)<1.or.max(index,render_index)>size(raster_sample_counts))return
            options%samples=raster_sample_counts(index)
            options%render_samples=raster_sample_counts(render_index)
            options%adaptive=c%adaptive%isChecked()
            options%auto_fps=s%viewport_quality%auto_fps
            valid=options%valid()
        end associate
    end function

    subroutine edit_quality(data)
        class(*),intent(inout),optional :: data
        type(quality_settings_t) :: options
        select type(s=>data)
        type is(studio_t)
            if(s%widgets%ribbon%syncing_quality)return
            if(read_quality(s,options))call set_viewport_quality(s,options,editing=.true.)
        end select
    end subroutine

    subroutine finish_quality(data)
        class(*),intent(inout),optional :: data
        type(quality_settings_t) :: options
        select type(s=>data)
        type is(studio_t)
            if(s%widgets%ribbon%syncing_quality)return
            if(.not.read_quality(s,options))call s%status%showMessage( &
                'Spacing, tolerance and target FPS must be positive. Restored the last valid settings.', &
                3500,warning=.true.,record=.false.)
            call sync_quality_controls(s)
        end select
    end subroutine

    subroutine set_viewport_quality(s,options,editing)
        type(studio_t),intent(inout) :: s
        type(quality_settings_t),intent(in) :: options
        logical,intent(in),optional :: editing
        logical :: repaint

        if(.not.options%valid())return
        associate(old=>s%viewport_quality)
            repaint=old%spacing/=options%spacing.or.old%tolerance/=options%tolerance.or. &
                (old%adaptive.neqv.options%adaptive).or.old%refinement_mib/=options%refinement_mib.or. &
                merge(old%render_samples/=options%render_samples,old%samples/=options%samples,s%display%render)
            if((old%auto_fps.neqv.options%auto_fps).or.old%target_fps/=options%target_fps)then
                s%navigation_scale=1.0_dp
                repaint=repaint.or.s%viewport_frame_is_preview
            end if
            old=options
        end associate
        call sync_quality_controls(s,editing)
        if(repaint)call s%surface%update()
    end subroutine

    function pixel_text(value) result(text)
        real(dp),intent(in) :: value
        character(:),allocatable :: text
        character(16) :: buffer
        real(dp) :: decoded

        text=number_text(value)
        if(value>=0.1_dp.or.value<1.0e-9_dp)return
        write(buffer,'(f12.9)')value
        read(buffer,*)decoded
        if(decoded==value)text='0'//buffer(index(buffer,'.'):verify(buffer,'0 ',back=.true.))
    end function pixel_text

    subroutine sync_quality_controls(s,editing)
        type(studio_t),intent(inout) :: s
        logical,intent(in),optional :: editing
        type(quality_settings_t) :: options
        logical :: keep_text

        keep_text=.false.
        if(present(editing))keep_text=editing
        associate(c=>s%widgets%ribbon)
            if(c%quality_button%isNull().or.c%syncing_quality)return
            c%syncing_quality=.true.
            call c%auto_fps%setChecked(s%viewport_quality%auto_fps)
            if(.not.c%quality_bar%isNull())then
                options=s%viewport_quality
                if(.not.keep_text)then
                    call c%spacing%setText(pixel_text(options%spacing))
                    call c%tolerance%setText(pixel_text(options%tolerance))
                    call c%refinement_mib%setText(integer_text(options%refinement_mib))
                    call c%target_fps%setText(pixel_text(options%target_fps))
                end if
                call c%adaptive%setChecked(options%adaptive)
                call c%tolerance%setEnabled(options%adaptive)
                call c%refinement_mib%setEnabled(options%adaptive)
                call c%antialiasing%setCurrentIndex(findloc(raster_sample_counts,options%samples,dim=1)-1)
                call c%render_aa%setCurrentIndex(findloc(raster_sample_counts,options%render_samples,dim=1)-1)
            end if
            c%syncing_quality=.false.
        end associate
    end subroutine sync_quality_controls
end module forcad_studio_quality_controls
