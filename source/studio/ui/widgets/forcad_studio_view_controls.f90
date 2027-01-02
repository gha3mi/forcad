module forcad_studio_view_controls
    use qt, only: QWidget,QHBoxLayout,QVBoxLayout,QLabel,QLineEdit,QComboBox,QCheckBox,QPushButton,QShortcut,Qt_WidgetWithChildrenShortcut
    use forcad_studio_state, only: studio_t,sync_tool_row,dp
    use forcad_studio_view_options, only: view_options_t,view_fields,option_groups,option_first,option_valid, &
        view_hex,parse_view_color,color_field,opt_minimum,opt_handle,opt_labels,opt_axes,opt_rotate,opt_scale,opt_nurbs
    use forcad_studio_tool_style, only: tool_row,tool_field,exit_options
    use forcad_studio_parameter_editor, only: parse_parameter_number
    use forcad_studio_labels, only: number_text,compact_scalar
    use forcad_studio_status_hints, only: set_status_hint
    use forcad_studio_signals, only: connect_notification
    implicit none(type,external)
    private
    public :: build_view_options,open_view_options,set_view_options,set_direct_nurbs

contains

    subroutine build_view_options(s,stack,page)
        type(studio_t),intent(inout),target :: s
        type(QVBoxLayout),intent(inout) :: stack
        type(QWidget),intent(in) :: page
        type(QHBoxLayout) :: row
        type(QPushButton) :: close_button,reset
        type(QShortcut) :: escape
        integer :: i

        associate(c=>s%widgets%ribbon)
            c%options_bar=QWidget(page)
            call c%options_bar%setObjectName('studioViewOptions')
            call c%options_bar%setProperty('liveTool',.true.)
            row=QHBoxLayout(c%options_bar)
            call tool_row(row)
            c%options_group=QComboBox(c%options_bar)
            call c%options_group%setAccessibleName('Viewport settings')
            do i=1,size(option_groups)
                call c%options_group%addItem(trim(option_groups(i)))
            end do
            call row%addWidget(c%options_group)
            do i=1,size(c%option_input)
                c%option_caption(i)=QLabel('',c%options_bar)
                call row%addWidget(c%option_caption(i))
                c%option_input(i)=QLineEdit(parent=c%options_bar)
                call tool_field(c%option_input(i))
                call row%addWidget(c%option_input(i),1)
                call connect_notification(c%option_input(i)%textChanged,edit_options,s)
                call c%option_input(i)%editingFinished%connect(finish_options,s)
            end do
            c%axis_labels=QCheckBox('Labels',c%options_bar)
            call row%addWidget(c%axis_labels)
            call c%axis_labels%clicked%connect(edit_options,s)
            c%direct_nurbs=QCheckBox(trim(view_fields(opt_nurbs)%label),c%options_bar)
            call set_status_hint(c%direct_nurbs,'Use CAD surfaces for face picking, Trace, shadows and reflections. Navigation stays sampled.')
            call row%addWidget(c%direct_nurbs)
            call c%direct_nurbs%clicked%connect(edit_options,s)
            call row%addStretch()
            reset=QPushButton('Reset',c%options_bar)
            call set_status_hint(reset,'Restore this group of viewport settings')
            call row%addWidget(reset)
            call reset%clicked%connect(reset_group,s)
            close_button=QPushButton('',c%options_bar)
            call close_button%setAccessibleName('Close viewport settings')
            call set_status_hint(close_button,'Close viewport settings · Esc')
            call s%strip%add_exit(close_button,exit_options)
            call stack%addWidget(c%options_bar)
            call connect_notification(c%options_group%currentIndexChanged,refresh_options,s)
            call close_button%clicked%connect(close_options,s)
            escape=QShortcut('Esc',c%options_bar)
            call escape%setContext(Qt_WidgetWithChildrenShortcut)
            call escape%activated%connect(close_options,s)
        end associate
    end subroutine

    subroutine open_view_options(s,group)
        type(studio_t),intent(inout) :: s
        integer,intent(in) :: group
        associate(c=>s%widgets%ribbon)
            c%lens_open=.false.
            call c%quality_button%setChecked(.false.)
            c%options_tab=s%widgets%ribbon_tabs%currentIndex()
            call c%options_group%setCurrentIndex(group-1)
            call sync_options(s)
            call sync_tool_row(s)
        end associate
    end subroutine

    subroutine close_options(data)
        class(*),intent(inout),optional :: data
        select type(s=>data)
        type is(studio_t)
            s%widgets%ribbon%options_tab=-1
            call sync_tool_row(s)
        end select
    end subroutine

    subroutine reset_group(data)
        class(*),intent(inout),optional :: data
        type(view_options_t) :: candidate
        integer :: group,first,last
        select type(s=>data)
        type is(studio_t)
            group=s%widgets%ribbon%options_group%currentIndex()+1
            if(group<1.or.group>size(option_groups))return
            first=option_first(group)
            last=option_first(group+1)-1
            candidate=s%options
            candidate%value(first:last)=view_fields(first:last)%initial
            call set_view_options(s,candidate)
        end select
    end subroutine

    subroutine finish_options(data)
        class(*),intent(inout),optional :: data
        select type(s=>data)
        type is(studio_t)
            associate(c=>s%widgets%ribbon)
                if(c%syncing_options.or.c%options_tab<0)return
                if(c%options_bar%boolProperty('invalidInput'))call s%status%showMessage( &
                    'Invalid viewport value. Restored the last valid settings.',3500,warning=.true.,record=.false.)
                call sync_options(s)
            end associate
        end select
    end subroutine

    subroutine refresh_options(data)
        class(*),intent(inout),optional :: data
        select type(s=>data)
        type is(studio_t)
            call sync_options(s)
        end select
    end subroutine

    subroutine sync_options(s)
        type(studio_t),intent(inout) :: s
        character(:),allocatable :: text,hint
        integer :: group,i,j
        associate(c=>s%widgets%ribbon)
            if(c%options_tab<0.or.c%syncing_options)return
            group=c%options_group%currentIndex()+1
            if(group<1.or.group>size(option_groups))return
            c%syncing_options=.true.
            call c%options_bar%setProperty('invalidInput',.false.)
            call c%axis_labels%setVisible(option_first(group)==opt_axes)
            call c%axis_labels%setChecked(s%options%value(opt_labels)>0)
            call c%direct_nurbs%setVisible(option_first(group)==opt_nurbs)
            call c%direct_nurbs%setChecked(s%options%nurbs())
            do j=1,size(c%option_input)
                i=option_first(group)+j-1
                call c%option_caption(j)%setVisible(i<min(option_first(group+1),opt_labels))
                call c%option_input(j)%setVisible(i<min(option_first(group+1),opt_labels))
                if(i>=min(option_first(group+1),opt_labels))cycle
                call c%option_caption(j)%setText(trim(view_fields(i)%label))
                call c%option_input(j)%setAccessibleName(trim(option_groups(group))//' · '//trim(view_fields(i)%label))
                if(view_fields(i)%kind==color_field)then
                    text=view_hex(s%options%value(i))
                    hint='Use #RRGGBB'
                    if(view_fields(i)%lower<0)hint=hint//' or auto for automatic contrast'
                else
                    text=option_text(i,s%options%value(i))
                    hint=trim(view_fields(i)%label)//' · Default '//option_text(i,view_fields(i)%initial)
                end if
                call set_status_hint(c%option_input(j),hint)
                call c%option_input(j)%setText(text)
            end do
            c%syncing_options=.false.
        end associate
    end subroutine

    function option_text(i,value) result(text)
        integer,intent(in) :: i
        real(dp),intent(in) :: value
        character(:),allocatable :: text
        if(value==view_fields(i)%initial)then
            text=compact_scalar(value)
        else
            text=number_text(value)
        end if
    end function

    subroutine edit_options(data)
        class(*),intent(inout),optional :: data
        type(view_options_t) :: candidate
        integer :: group,i,j
        character(:),allocatable :: text
        select type(s=>data)
        type is(studio_t)
            associate(c=>s%widgets%ribbon)
                if(c%syncing_options.or.c%options_tab<0)return
                group=c%options_group%currentIndex()+1
                if(group<1.or.group>size(option_groups))return
                call c%options_bar%setProperty('invalidInput',.true.)
                candidate=s%options
                do i=option_first(group),option_first(group+1)-1
                    if(i==opt_nurbs)then
                        candidate%value(i)=merge(1.0_dp,0.0_dp,c%direct_nurbs%isChecked())
                        cycle
                    end if
                    if(i==opt_labels)then
                        candidate%value(i)=merge(1.0_dp,0.0_dp,c%axis_labels%isChecked())
                        cycle
                    end if
                    j=i-option_first(group)+1
                    text=trim(c%option_input(j)%text())
                    if(view_fields(i)%kind==color_field)then
                        if(.not.parse_view_color(text,candidate%value(i)))return
                    else
                        if(text==option_text(i,s%options%value(i)))cycle
                        if(.not.parse_parameter_number(c%quality_validator,text,candidate%value(i)))return
                    end if
                    if(.not.option_valid(i,candidate%value(i)))return
                end do
                call c%options_bar%setProperty('invalidInput',.false.)
                call set_view_options(s,candidate,editing=.true.)
            end associate
        end select
    end subroutine

    subroutine set_direct_nurbs(s,enabled)
        type(studio_t),intent(inout) :: s
        logical,intent(in) :: enabled
        type(view_options_t) :: next

        if(s%options%nurbs().eqv.enabled)return
        next=s%options
        next%value(opt_nurbs)=merge(1.0_dp,0.0_dp,enabled)
        call set_view_options(s,next)
    end subroutine set_direct_nurbs

    subroutine set_view_options(s,options,editing)
        use forcad_studio_progressive, only: stop_output
        type(studio_t),intent(inout) :: s
        type(view_options_t),intent(in) :: options
        logical,intent(in),optional :: editing
        logical :: repaint,live
        integer :: i
        live=.false.
        if(present(editing))live=editing
        repaint=any(s%options%value(opt_handle:)/=options%value(opt_handle:))
        if(s%options%value(opt_minimum)/=options%value(opt_minimum))then
            s%navigation_scale=1.0_dp
            repaint=repaint.or.s%viewport_frame_is_preview
        end if
        if(s%options%nurbs().neqv.options%nurbs())then
            call stop_output(s,redraw=.false.)
            if(associated(s%display_cache%rays))call s%display_cache%ray_worker%requestInterruption()
        end if
        s%options=options
        if(s%transform_mode==2.or.s%transform_mode==3)then
            do i=1,3
                call s%widgets%transform_inputs(i)%setSingleStep(options%value(merge(opt_rotate,opt_scale,s%transform_mode==2)))
            end do
        end if
        if(.not.live)call sync_options(s)
        if(repaint)call s%surface%update()
    end subroutine
end module forcad_studio_view_controls
