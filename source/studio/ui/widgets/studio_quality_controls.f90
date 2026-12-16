module studio_quality_controls
    use qt, only: QWidget,QToolButton,QPushButton,QLabel,QHBoxLayout,QVBoxLayout,QSlider,QCheckBox,Qt_Horizontal,QComboBox, &
        QLineEdit,QRegularExpressionValidator,QShortcut,Qt_WidgetWithChildrenShortcut
    use forcad_raster, only: raster_sample_counts
    use studio_display_sampling_policy, only: quality_settings_t,quality_settings
    use studio_commands, only: viewport_quality_names,quality_fast,quality_custom
    use studio_state, only: studio_t,sync_tool_row,dp
    use studio_tool_style, only: tool_row,tool_field,exit_quality
    use studio_viewport_camera, only: set_interactive_quality
    use studio_parameter_editor, only: parameter_number_pattern,parse_parameter_number
    use studio_presentation_text, only: number_text,integer_text
    use studio_status_hints, only: set_status_hint
    use studio_icons, only: line_icon,icon_quality,icon_fast_shaded
    use studio_signals, only: connect_notification
    implicit none(type,external)
    private
    public :: build_quality_controls,build_quality_bar,set_viewport_quality,sync_quality_controls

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
            call c%quality_button%setText(trim(viewport_quality_names(s%viewport_quality)))
            call style_tile(c%quality_button,.true.)
            call set_status_hint(c%quality_button,'Choose a quality preset or edit display sampling, refinement and antialiasing.')
            call c%quality_button%clicked%connect(toggle_bar,s)
            call column%addWidget(c%quality_button)
            c%navigation_detail=QToolButton(group)
            call c%navigation_detail%setObjectName('studioNavigationDetail')
            call c%navigation_detail%setText('Fast navigation')
            call c%navigation_detail%setAccessibleName('Fast navigation')
            call c%navigation_detail%setIcon(line_icon(icon_fast_shaded))
            call c%navigation_detail%setCheckable(.true.)
            call style_tile(c%navigation_detail,.true.)
            call set_status_hint(c%navigation_detail,'Reduce detail during orbit, pan and zoom. Restore the chosen quality when movement stops.')
            call c%navigation_detail%clicked%connect(navigation_detail_clicked,s)
            call column%addWidget(c%navigation_detail)
        end associate
    end subroutine build_quality_controls

    subroutine build_quality_bar(s,stack,page)
        type(studio_t),intent(inout),target :: s
        type(QVBoxLayout),intent(inout) :: stack
        type(QWidget),intent(in) :: page
        type(QHBoxLayout) :: row
        type(QPushButton) :: close_button
        type(QShortcut) :: escape
        integer :: i

        associate(c=>s%widgets%ribbon)
            c%quality_bar=QWidget(page)
            call c%quality_bar%setObjectName('studioQualityBar')
            call c%quality_bar%setProperty('liveTool',.true.)
            row=QHBoxLayout(c%quality_bar)
            call tool_row(row)
            c%quality_preset=QLabel('',c%quality_bar)
            call c%quality_preset%setObjectName('studioQualityPreset')
            call c%quality_preset%setAccessibleName('Current viewport quality')
            ! Reserve the longest preset so changing quality never moves the slider under the pointer.
            call c%quality_preset%setMinimumWidth(maxval([(c%quality_preset%textWidth(trim(viewport_quality_names(i))), &
                i=quality_fast,quality_custom)])+6)
            call row%addWidget(c%quality_preset)
            c%quality_slider=QSlider(Qt_Horizontal,c%quality_bar)
            call c%quality_slider%setObjectName('studioViewportQuality')
            call c%quality_slider%setAccessibleName('Viewport quality preset')
            call c%quality_slider%setProperty('viewportSlider',.true.)
            call c%quality_slider%setRange(quality_fast,quality_custom)
            call c%quality_slider%setPageStep(1)
            call c%quality_slider%setProperty('tracking',.false.)
            call c%quality_slider%setMinimumSize(74,24)
            call c%quality_slider%setMaximumWidth(164)
            call set_status_hint(c%quality_slider,'Fast, Balanced, Fine, Presentation or Custom · Use the arrow keys to step')
            call row%addWidget(c%quality_slider,2)
            call row%addSpacing(4)
            c%quality_validator=QRegularExpressionValidator(parameter_number_pattern,c%quality_bar)
            call add_field(c%spacing,'Spacing','Target spacing for the base display grid in pixels · Smaller values retain more detail')
            c%adaptive=QCheckBox('Adaptive',c%quality_bar)
            call c%adaptive%setObjectName('studioQualityAdaptive')
            call set_status_hint(c%adaptive,'Refine curved geometry as it grows on screen')
            call row%addWidget(c%adaptive)
            call row%addSpacing(4)
            call add_field(c%tolerance,'Tolerance','Target display error in pixels · Smaller values refine curved areas more')
            c%antialiasing=QComboBox(c%quality_bar)
            call c%antialiasing%setObjectName('studioQualitySamples')
            call c%antialiasing%setAccessibleName('Antialiasing samples per pixel')
            call c%antialiasing%setFixedWidth(90)
            do i=1,size(raster_sample_counts)
                call c%antialiasing%addItem(integer_text(raster_sample_counts(i))//'× AA')
            end do
            call set_status_hint(c%antialiasing,'Antialiasing samples per pixel · Higher values smooth edges and take longer')
            call row%addWidget(c%antialiasing)
            call row%addStretch()
            close_button=QPushButton('',c%quality_bar)
            call close_button%setObjectName('studioQualityClose')
            call close_button%setAccessibleName('Close quality settings')
            call set_status_hint(close_button,'Close quality settings · Esc')
            call s%strip%add_exit(close_button,exit_quality)
            call stack%addWidget(c%quality_bar)
            call sync_quality_controls(s)
            call c%quality_slider%sliderMoved%connect(show_quality_preset,s)
            call c%quality_slider%valueChanged%connect(quality_changed,s)
            call c%adaptive%clicked%connect(edit_quality,s)
            call connect_notification(c%antialiasing%currentIndexChanged,edit_quality,s)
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
            call tool_field(field)
            call row%addWidget(field,1)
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
            if(s%widgets%ribbon%quality_button%isChecked())call s%widgets%ribbon%quality_slider%setFocus()
        end select
    end subroutine toggle_bar

    subroutine close_bar(data)
        class(*),intent(inout),optional :: data
        select type(s=>data)
        type is(studio_t)
            call s%widgets%ribbon%quality_button%setChecked(.false.)
            call sync_tool_row(s)
            call s%widgets%ribbon%quality_button%setFocus()
        end select
    end subroutine close_bar

    subroutine show_quality_preset(value,data)
        integer,intent(in) :: value
        class(*),intent(inout),optional :: data
        select type(s=>data)
        type is(studio_t)
            call s%widgets%ribbon%quality_button%setText(trim(viewport_quality_names(value)))
            call s%widgets%ribbon%quality_preset%setText(trim(viewport_quality_names(value)))
        end select
    end subroutine show_quality_preset

    subroutine quality_changed(value,data)
        integer,intent(in) :: value
        class(*),intent(inout),optional :: data
        select type(s=>data)
        type is(studio_t)
            if(.not.s%widgets%ribbon%syncing_quality)call set_viewport_quality(s,value)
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
            if(c%quality_slider%isNull().or.c%syncing_quality)return
            c%syncing_quality=.true.
            call c%quality_slider%setValue(s%viewport_quality)
            call show_quality_preset(s%viewport_quality,s)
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
            end if
            c%syncing_quality=.false.
        end associate
    end subroutine sync_quality_controls
end module studio_quality_controls
