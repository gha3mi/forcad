module studio_quality_controls
    use qt, only: QWidget,QToolButton,QLabel,QHBoxLayout,QVBoxLayout,QSlider,QCheckBox,Qt_Horizontal,QComboBox, &
        QLineEdit,QRegularExpressionValidator,QShortcut,Qt_WidgetWithChildrenShortcut
    use forcad_raster, only: raster_sample_counts
    use studio_display_sampling_policy, only: quality_settings_t,quality_settings
    use studio_commands, only: viewport_quality_names,quality_fast,quality_custom
    use studio_state, only: studio_t,sync_tool_row,dp
    use studio_viewport_camera, only: set_interactive_quality
    use studio_parameter_editor, only: parameter_number_pattern,parse_parameter_number
    use studio_presentation_text, only: number_text,integer_text
    use studio_status_hints, only: set_status_hint
    use studio_icons, only: line_icon,icon_settings,icon_close
    use studio_signals, only: connect_notification
    implicit none(type,external)
    private
    public :: build_quality_controls,build_quality_bar,set_viewport_quality,sync_quality_controls,set_performance

contains

    subroutine build_quality_controls(s,group,column)
        type(studio_t),intent(inout),target :: s
        type(QWidget),intent(in) :: group
        type(QVBoxLayout),intent(inout) :: column
        type(QHBoxLayout) :: levels,navigation

        call column%setSpacing(1)
        levels=QHBoxLayout()
        call levels%setSpacing(6)
        call column%addLayout(levels)
        associate(controls=>s%widgets%ribbon)
            controls%quality_slider=QSlider(Qt_Horizontal,group)
            call controls%quality_slider%setObjectName('studioViewportQuality')
            call controls%quality_slider%setAccessibleName('Viewport quality')
            call controls%quality_slider%setProperty('viewportSlider',.true.)
            call controls%quality_slider%setRange(quality_fast,quality_custom)
            call controls%quality_slider%setPageStep(1)
            call controls%quality_slider%setProperty('tracking',.false.)
            call controls%quality_slider%setMinimumSize(86,24)
            call set_status_hint(controls%quality_slider,'Viewport quality · Fast, Balanced, Fine, Presentation or Custom · Use the arrows to step')
            call levels%addWidget(controls%quality_slider)
            controls%quality_label=QLabel('',group)
            call controls%quality_label%setObjectName('studioViewportQualityLabel')
            call controls%quality_label%setMinimumWidth(84)
            call levels%addWidget(controls%quality_label)
            controls%navigation_detail=QCheckBox('Fast navigation',group)
            call controls%navigation_detail%setObjectName('studioNavigationDetail')
            call set_status_hint(controls%navigation_detail,'Use a lighter preview during orbit, pan and zoom. Restore the chosen quality when movement stops.')
            navigation=QHBoxLayout()
            call navigation%addWidget(controls%navigation_detail)
            call navigation%addStretch()
            controls%quality_button=QToolButton(group)
            call controls%quality_button%setObjectName('studioQualitySettings')
            call controls%quality_button%setAccessibleName('Viewport quality settings')
            call controls%quality_button%setCheckable(.true.)
            call controls%quality_button%setIcon(line_icon(icon_settings))
            call controls%quality_button%setIconSize(16,16)
            call controls%quality_button%setFixedSize(26,24)
            call set_status_hint(controls%quality_button,'Edit sample spacing, refinement and antialiasing · Show viewport performance')
            call controls%quality_button%clicked%connect(toggle_bar,s)
            call navigation%addWidget(controls%quality_button)
            call column%addLayout(navigation)
            call sync_quality_controls(s)
            call controls%quality_slider%sliderMoved%connect(preview_quality_label,s)
            call controls%quality_slider%valueChanged%connect(quality_changed,s)
            call controls%navigation_detail%clicked%connect(navigation_detail_clicked,s)
        end associate
    end subroutine build_quality_controls

    subroutine build_quality_bar(s,stack,page)
        type(studio_t),intent(inout),target :: s
        type(QVBoxLayout),intent(inout) :: stack
        type(QWidget),intent(in) :: page
        type(QHBoxLayout) :: row
        type(QLabel) :: title
        type(QToolButton) :: close_button
        type(QShortcut) :: escape
        integer :: i

        associate(c=>s%widgets%ribbon)
            c%quality_bar=QWidget(page)
            call c%quality_bar%setObjectName('studioQualityBar')
            call c%quality_bar%setProperty('liveTool',.true.)
            row=QHBoxLayout(c%quality_bar)
            call row%setContentsMargins(10,2,6,2)
            call row%setSpacing(6)
            title=QLabel('Quality')
            call title%setObjectName('studioToolCaption')
            call row%addWidget(title)
            c%quality_validator=QRegularExpressionValidator(parameter_number_pattern,c%quality_bar)
            call add_field(c%spacing,'Spacing','Target spacing for the base display grid in pixels · Smaller values retain more detail')
            call row%addSpacing(8)
            c%adaptive=QCheckBox('Adaptive',c%quality_bar)
            call c%adaptive%setObjectName('studioQualityAdaptive')
            call set_status_hint(c%adaptive,'Refine curved geometry as it grows on screen')
            call row%addWidget(c%adaptive)
            call add_field(c%tolerance,'Tolerance','Target display error in pixels · Smaller values refine curved areas more')
            call row%addSpacing(8)
            call row%addWidget(QLabel('Antialiasing'))
            c%antialiasing=QComboBox(c%quality_bar)
            call c%antialiasing%setObjectName('studioQualitySamples')
            call c%antialiasing%setAccessibleName('Antialiasing samples per pixel')
            call c%antialiasing%setFixedWidth(72)
            do i=1,size(raster_sample_counts)
                call c%antialiasing%addItem(integer_text(raster_sample_counts(i))//'×')
            end do
            call set_status_hint(c%antialiasing,'Samples per pixel for shaded faces and meshes · Higher values smooth edges and take longer')
            call row%addWidget(c%antialiasing)
            call row%addSpacing(8)
            c%performance=QCheckBox('Performance',c%quality_bar)
            call c%performance%setObjectName('studioQualityPerformance')
            call set_status_hint(c%performance,'Show frame rate, render time and viewport cache size in the status bar')
            call row%addWidget(c%performance)
            call row%addStretch()
            close_button=QToolButton(c%quality_bar)
            call close_button%setAccessibleName('Close quality settings')
            call close_button%setIcon(line_icon(icon_close))
            call close_button%setIconSize(14,14)
            call close_button%setFixedSize(26,26)
            call set_status_hint(close_button,'Close quality settings · Esc')
            call row%addWidget(close_button)
            call stack%addWidget(c%quality_bar)
            call sync_quality_controls(s)
            call c%adaptive%clicked%connect(edit_quality,s)
            call connect_notification(c%antialiasing%currentIndexChanged,edit_quality,s)
            call c%performance%clicked%connect(performance_clicked,s)
            call close_button%clicked%connect(close_bar,s)
            escape=QShortcut('Esc',c%quality_bar)
            call escape%setContext(Qt_WidgetWithChildrenShortcut)
            call escape%activated%connect(close_bar,s)
        end associate

    contains
        subroutine add_field(field,name,hint)
            type(QLineEdit),intent(out) :: field
            character(*),intent(in) :: name,hint
            call row%addWidget(QLabel(name))
            field=QLineEdit(parent=s%widgets%ribbon%quality_bar)
            call field%setObjectName('studioQuality'//name)
            call field%setAccessibleName(name//' in pixels')
            call set_status_hint(field,hint)
            call field%setFixedWidth(88)
            call row%addWidget(field)
            call row%addWidget(QLabel('px'))
            call connect_notification(field%textChanged,edit_quality,s)
            call field%editingFinished%connect(finish_quality,s)
        end subroutine add_field
    end subroutine build_quality_bar

    subroutine toggle_bar(data)
        class(*),intent(inout),optional :: data
        select type(s=>data)
        type is(studio_t)
            call sync_quality_controls(s)
            call sync_tool_row(s)
        end select
    end subroutine toggle_bar

    subroutine close_bar(data)
        class(*),intent(inout),optional :: data
        select type(s=>data)
        type is(studio_t)
            call s%widgets%ribbon%quality_button%setChecked(.false.)
            call sync_tool_row(s)
        end select
    end subroutine close_bar

    subroutine preview_quality_label(value,data)
        integer,intent(in) :: value
        class(*),intent(inout),optional :: data
        select type(s=>data)
        type is(studio_t)
            call s%widgets%ribbon%quality_label%setText(trim(viewport_quality_names(value)))
        end select
    end subroutine preview_quality_label

    subroutine quality_changed(value,data)
        integer,intent(in) :: value
        class(*),intent(inout),optional :: data
        select type(s=>data)
        type is(studio_t)
            associate(c=>s%widgets%ribbon)
                if(c%syncing_quality)return
                call set_viewport_quality(s,value)
                if(value==quality_custom.and.c%quality_button%isEnabled())then
                    call c%quality_button%setChecked(.true.)
                    call sync_tool_row(s)
                end if
            end associate
        end select
    end subroutine quality_changed

    subroutine navigation_detail_clicked(data)
        class(*),intent(inout),optional :: data
        select type(s=>data)
        type is(studio_t)
            call set_interactive_quality(s,s%widgets%ribbon%navigation_detail%isChecked())
        end select
    end subroutine navigation_detail_clicked

    subroutine edit_quality(data)
        class(*),intent(inout),optional :: data
        type(quality_settings_t) :: options
        integer :: index

        select type(s=>data)
        type is(studio_t)
            associate(c=>s%widgets%ribbon)
                if(c%syncing_quality)return
                if(.not.parse_parameter_number(c%quality_validator,c%spacing%text(),options%spacing))return
                if(.not.parse_parameter_number(c%quality_validator,c%tolerance%text(),options%tolerance))return
                index=c%antialiasing%currentIndex()+1
                if(index<1.or.index>size(raster_sample_counts))return
                options%samples=raster_sample_counts(index)
                options%adaptive=c%adaptive%isChecked()
                if(.not.options%valid())return
                call set_viewport_quality(s,quality_custom,options,editing=.true.)
            end associate
        end select
    end subroutine edit_quality

    subroutine finish_quality(data)
        class(*),intent(inout),optional :: data
        real(dp) :: value
        logical :: valid

        select type(s=>data)
        type is(studio_t)
            associate(c=>s%widgets%ribbon)
                if(c%syncing_quality)return
                valid=parse_parameter_number(c%quality_validator,c%spacing%text(),value)
                if(valid)valid=value>0
                if(valid)valid=parse_parameter_number(c%quality_validator,c%tolerance%text(),value)
                if(valid)valid=value>0
                if(.not.valid)call s%status%showMessage('Spacing and tolerance must be positive pixel values. Restored the last valid settings.', &
                    3500,warning=.true.,record=.false.)
            end associate
            call sync_quality_controls(s)
        end select
    end subroutine finish_quality

    subroutine performance_clicked(data)
        class(*),intent(inout),optional :: data
        select type(s=>data)
        type is(studio_t)
            call set_performance(s,s%widgets%ribbon%performance%isChecked())
        end select
    end subroutine performance_clicked

    subroutine set_performance(s,enabled)
        type(studio_t),intent(inout) :: s
        logical,intent(in) :: enabled

        if(enabled.eqv.s%show_performance)return
        s%show_performance=enabled
        call sync_quality_controls(s)
        if(enabled)call s%surface%update()
    end subroutine set_performance

    subroutine set_viewport_quality(s,quality,custom,editing)
        type(studio_t),intent(inout) :: s
        integer,intent(in) :: quality
        type(quality_settings_t),intent(in),optional :: custom
        logical,intent(in),optional :: editing

        if(quality<quality_fast.or.quality>quality_custom)return
        if(quality==s%viewport_quality.and..not.present(custom))return
        if(present(custom))then
            if(.not.custom%valid())return
            s%custom_quality=custom
        end if
        s%viewport_quality=quality
        call sync_quality_controls(s,editing)
        call s%surface%update()
    end subroutine set_viewport_quality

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
            if(.not.s%show_performance)then
                s%frames_drawn=0
                s%last_frame=0
                call s%status%setPerformance('')
            end if
            if(c%quality_slider%isNull().or.c%syncing_quality)return
            c%syncing_quality=.true.
            call c%quality_slider%setValue(s%viewport_quality)
            call c%quality_label%setText(trim(viewport_quality_names(s%viewport_quality)))
            call c%navigation_detail%setChecked(s%interactive_quality)
            if(.not.c%quality_bar%isNull())then
                options=quality_settings(s%viewport_quality,s%custom_quality)
                if(.not.keep_text)then
                    call c%spacing%setText(pixel_text(options%spacing))
                    call c%tolerance%setText(pixel_text(options%tolerance))
                end if
                call c%adaptive%setChecked(options%adaptive)
                call c%tolerance%setEnabled(options%adaptive)
                call c%antialiasing%setCurrentIndex(findloc(raster_sample_counts,options%samples,dim=1)-1)
                call c%performance%setChecked(s%show_performance)
            end if
            c%syncing_quality=.false.
        end associate
    end subroutine sync_quality_controls
end module studio_quality_controls
