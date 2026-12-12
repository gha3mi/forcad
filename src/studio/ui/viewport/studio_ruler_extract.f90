module studio_ruler_extract
    use qt,only: QWidget,QLabel,QLineEdit,QPushButton,QHBoxLayout,QVBoxLayout,QShortcut,Qt_WidgetWithChildrenShortcut
    use studio_state,only: studio_t,dp,live_patch_grid,callback_workspace
    use studio_edit_history,only: document_undo_stamp
    use studio_forcad,only: rk,extract_native_slice,evaluate_patch,sample_patch_geometry
    use studio_single_patch,only: copy_single_patch_geometry
    use studio_presentation_text,only: number_text
    use studio_signals,only: connect_notification
    use studio_icons,only: line_icon,icon_check,icon_close
    use studio_status_hints,only: set_status_hint
    use studio_parameter_editor,only: parse_parameter_number
    use studio_theme,only: studio_style_primary
    implicit none(type,external)
    private
    public :: build_ruler_extract,start_ruler_extract,cancel_ruler_extract,finish_ruler_extract,move_ruler_handle,ruler_current,sync_ruler_extract
    abstract interface
        subroutine extract_callback(s,axis,lower,upper,section,error)
            import studio_t,dp
            implicit none(type,external)
            type(studio_t),intent(inout),target :: s
            integer,intent(in) :: axis
            real(dp),intent(in) :: lower,upper
            logical,intent(in) :: section
            character(:),allocatable,intent(out) :: error
        end subroutine
    end interface
    procedure(extract_callback),pointer :: extract=>null()
contains
    subroutine build_ruler_extract(s,layout,writer)
        type(studio_t),intent(inout),target :: s
        type(QVBoxLayout),intent(inout) :: layout
        procedure(extract_callback) :: writer
        type(QHBoxLayout) :: row
        type(QShortcut) :: escape
        type(QPushButton) :: cancel
        integer :: i
        extract=>writer
        associate(e=>s%extraction)
            e%bar=QWidget()
            call e%bar%setObjectName('studioRulerExtract')
            row=QHBoxLayout(e%bar)
            call row%setContentsMargins(6,3,6,3)
            call row%setSpacing(4)
            e%title=QLabel('')
            call row%addWidget(e%title)
            do i=1,2
                e%field(i)=QLineEdit(parent=e%bar)
                call e%field(i)%setMinimumWidth(48)
                call e%field(i)%setMaxLength(128)
                call set_status_hint(e%field(i),'Edit the parameter or drag its handle · Enter to extract · Esc to cancel')
                call row%addWidget(e%field(i),1)
                call connect_notification(e%field(i)%textChanged,edit_values,s%callback)
                call e%field(i)%returnPressed%connect(finish_button,s%callback)
            end do
            e%finish=QPushButton('Extract')
            call e%finish%setIcon(line_icon(icon_check))
            call e%finish%setIconSize(16,16)
            call studio_style_primary(e%finish)
            call set_status_hint(e%finish,'Extract using the current ruler positions · Enter')
            cancel=QPushButton('')
            call cancel%setAccessibleName('Cancel extraction')
            call cancel%setIcon(line_icon(icon_close))
            call cancel%setIconSize(16,16)
            call cancel%setFixedWidth(28)
            call set_status_hint(cancel,'Cancel extraction · Esc')
            call row%addWidget(e%finish)
            call row%addWidget(cancel)
            call e%finish%clicked%connect(finish_button,s%callback)
            call cancel%clicked%connect(cancel_button,s%callback)
            escape=QShortcut('Esc',e%bar)
            call escape%setContext(Qt_WidgetWithChildrenShortcut)
            call escape%activated%connect(cancel_button,s%callback)
            call layout%addWidget(e%bar)
            call e%bar%hide()
        end associate
    end subroutine

    logical function ruler_current(s)
        type(studio_t),intent(in) :: s
        associate(e=>s%extraction)
            ruler_current=e%handles>0.and.e%id==s%live_scene%variant.and.e%kind==s%entity_kind.and.s%live_scene%valid.and. &
                e%stamp==document_undo_stamp(s%document).and.e%document==s%document%document_revision.and.s%selected_multipatch==0.and.s%selected_mesh==0
        end associate
    end function

    subroutine cancel_ruler_extract(s)
        type(studio_t),intent(inout) :: s
        associate(e=>s%extraction)
            if(e%handles==0)return
            e%handles=0
            e%active=0
            if(allocated(e%source%geometry))deallocate(e%source%geometry)
            e%guides(1)=live_patch_grid()
            e%guides(2)=live_patch_grid()
            call e%bar%hide()
            call s%domain%update()
            call s%surface%QtfWidget%update()
        end associate
    end subroutine

    subroutine start_ruler_extract(s,section)
        type(studio_t),intent(inout) :: s
        logical,intent(in) :: section
        call cancel_ruler_extract(s)
        if(.not.s%live_scene%valid.or.s%selected_multipatch>0.or.s%selected_mesh>0)return
        if(section.and.s%entity_kind==1)return
        associate(e=>s%extraction)
            e%id=s%live_scene%variant
            e%kind=s%entity_kind
            call copy_single_patch_geometry(e%kind,e%id,e%source%geometry,catalog=s%document%patches)
            if(.not.allocated(e%source%geometry))return
            e%document=s%document%document_revision
            e%stamp=document_undo_stamp(s%document)
            e%handles=merge(1,2,section)
            call e%bar%show()
            call e%field(2)%setVisible(.not.section)
            e%axis=0
            call sync_ruler_extract(s)
            call s%domain%setFocus()
        end associate
    end subroutine

    subroutine sync_ruler_extract(s)
        type(studio_t),intent(inout) :: s
        real(dp) :: lo,hi
        character(3),parameter :: axes='UVW'
        associate(e=>s%extraction)
            if(e%handles==0)return
            if(.not.ruler_current(s))then
                call cancel_ruler_extract(s)
                return
            end if
            if(e%axis==s%knot_axis)return
            e%axis=s%knot_axis
            e%active=0
            lo=s%live_scene%bounds(1,e%axis)
            hi=s%live_scene%bounds(2,e%axis)
            e%values=lo+[0.25_dp,0.75_dp]*(hi-lo)
            if(e%handles==1)then
                e%values(1)=(lo+hi)/2
                if(s%live_probe%valid)e%values(1)=s%live_probe%parameters(e%axis)
                call e%title%setText('Section '//axes(e%axis:e%axis))
                call e%field(1)%setAccessibleName('Section parameter')
            else
                call e%title%setText('Range '//axes(e%axis:e%axis))
                call e%field(1)%setAccessibleName('Lower bound')
                call e%field(2)%setAccessibleName('Upper bound')
            end if
            call show_values(s)
        end associate
    end subroutine

    subroutine show_values(s)
        type(studio_t),intent(inout) :: s
        integer :: i
        associate(e=>s%extraction)
            e%sync=.true.
            do i=1,e%handles
                call e%field(i)%setText(number_text(e%values(i)))
            end do
            e%sync=.false.
            call sample_guides(s)
        end associate
    end subroutine

    subroutine edit_values(data)
        class(*),optional,intent(inout) :: data
        integer :: i
        real(dp) :: v(2)
        type(studio_t),pointer :: s

        s=>callback_workspace(data)
        if(.not.associated(s))return
        associate(e=>s%extraction)
            if(e%sync.or..not.ruler_current(s))return
            call e%finish%setEnabled(.false.)
            v=e%values
            do i=1,e%handles
                if(.not.parse_parameter_number(s%widgets%interval_validator,e%field(i)%text(),v(i)))return
                if(v(i)<s%live_scene%bounds(1,e%axis).or.v(i)>s%live_scene%bounds(2,e%axis))return
            end do
            if(e%handles==2.and.v(2)<=v(1))return
            e%values=v
            call sample_guides(s)
        end associate
    end subroutine

    subroutine move_ruler_handle(s,value,press)
        type(studio_t),intent(inout) :: s
        real(dp),intent(in) :: value
        logical,intent(in) :: press
        real(dp) :: v
        associate(e=>s%extraction)
            if(.not.ruler_current(s))return
            v=max(s%live_scene%bounds(1,e%axis),min(s%live_scene%bounds(2,e%axis),value))
            if(press)e%active=minloc(abs(e%values(:e%handles)-v),dim=1)
            if(e%active==0)return
            if(e%handles==2)then
                if(e%active==1.and.v>=e%values(2))return
                if(e%active==2.and.v<=e%values(1))return
            end if
            if(e%values(e%active)==v)return
            e%values(e%active)=v
            call show_values(s)
        end associate
    end subroutine

    subroutine sample_guides(s)
        type(studio_t),intent(inout) :: s
        class(*),allocatable :: piece
        real(rk),allocatable :: xyz(:,:),controls(:,:),point(:)
        character(:),allocatable :: error
        integer :: i
        associate(e=>s%extraction)
            call e%finish%setEnabled(.false.)
            do i=1,e%handles
                associate(g=>e%guides(i))
                    g=live_patch_grid()
                    if(e%kind==1)then
                        point=evaluate_patch(e%source%geometry,[real(e%values(i),rk),0.0_rk,0.0_rk],[0,0,0])
                        if(size(point)==0)return
                        allocate(g%points(3,1),source=0.0_dp)
                        g%points(:size(point),1)=point
                    else
                        call extract_native_slice(e%source%geometry,e%axis,real(e%values(i),rk),piece,error)
                        if(len(error)>0)return
                        g%counts(:e%kind-1)=merge(41,13,e%kind==2)
                        if(.not.sample_patch_geometry(piece,g%counts,xyz,controls))return
                        allocate(g%points(3,size(xyz,1)),source=0.0_dp)
                        g%points(:size(xyz,2),:)=transpose(xyz)
                    end if
                end associate
            end do
            call e%finish%setEnabled(.true.)
            call s%domain%update()
            call s%surface%QtfWidget%update()
        end associate
    end subroutine

    subroutine finish_ruler_extract(s)
        type(studio_t),intent(inout),target :: s
        character(:),allocatable :: error
        real(dp) :: values(2)
        integer :: axis,count
        if(.not.ruler_current(s))then
            call cancel_ruler_extract(s)
            return
        end if
        if(.not.s%extraction%finish%isEnabled())then
            call s%status%showMessage('Enter ordered values within the active parameter range.',3800,warning=.true.,record=.false.)
            return
        end if
        values=s%extraction%values
        axis=s%extraction%axis
        count=s%extraction%handles
        call extract(s,axis,values(1),values(2),count==1,error)
        if(len(error)>0)then
            call s%status%showMessage(error,5000,warning=.true.)
        else
            call cancel_ruler_extract(s)
        end if
    end subroutine

    subroutine finish_button(data)
        class(*),optional,intent(inout) :: data
        type(studio_t),pointer :: s

        s=>callback_workspace(data)
        if(associated(s))call finish_ruler_extract(s)
    end subroutine

    subroutine cancel_button(data)
        class(*),optional,intent(inout) :: data
        type(studio_t),pointer :: s

        s=>callback_workspace(data)
        if(associated(s))call cancel_ruler_extract(s)
    end subroutine
end module studio_ruler_extract
