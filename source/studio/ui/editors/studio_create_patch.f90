! An independent patch copy uses the same working frame and units as other live tools.
module studio_create_patch
    use qt, only: QComboBox,QHBoxLayout,QLabel,QLineEdit,QPushButton,QVBoxLayout,QWidget, &
        QFontMetrics,Qt_ElideMiddle,Qt_PlainText,QSizePolicy_Ignored,QSizePolicy_Fixed
    use qt_core, only: qt_slot
    use studio_tool_style, only: tool_row,tool_field,tool_number,exit_copy,tool_shortcuts
    use studio_theme, only: studio_style_primary
    use studio_signals, only: connect_notification
    use studio_status_hints, only: set_status_hint
    use studio_state, only: studio_t,dp,sync_tool_row
    use studio_edit_history, only: document_undo_stamp
    use studio_units, only: length_caption,model_length
    use studio_scene, only: project_geometry_targets
    use studio_single_patch, only: single_patch_count,single_patch_name,active_patch_id,studio_patch_catalog
    implicit none(type, external)
    private
    public :: build_copy_bar,begin_offset_copy,cancel_offset_copy,read_copy_fields,copy_patch_name

    character(7),parameter :: geometry_names(*)=[character(7)::'Curve','Surface','Volume']

contains

    subroutine build_copy_bar(s,layout,parent,finish)
        type(studio_t),intent(inout),target :: s
        type(QVBoxLayout),intent(inout) :: layout
        type(QWidget),intent(in) :: parent
        procedure(qt_slot) :: finish
        type(QHBoxLayout) :: row
        type(QPushButton) :: dismiss
        character(*),parameter :: xyz='XYZ'
        integer :: i

        associate(t=>s%copy_tool)
            t%bar=QWidget(parent)
            call t%bar%setObjectName('studioOffsetCopyBar')
            call t%bar%setProperty('liveTool',.true.)
            row=QHBoxLayout(t%bar)
            call tool_row(row)
            t%geometry=QComboBox(t%bar)
            call t%geometry%setAccessibleName('Geometry type')
            call set_status_hint(t%geometry,'Choose a curve, surface or volume to copy')
            call row%addWidget(t%geometry)
            t%source=QComboBox(t%bar)
            call t%source%setObjectName('studioCopySource')
            call t%source%setAccessibleName('Source patch')
            call set_status_hint(t%source,'Choose the patch to copy')
            call t%source%setMinimumWidth(84)
            call t%source%setMaximumWidth(250)
            call t%source%setSizePolicy(QSizePolicy_Ignored,QSizePolicy_Fixed)
            call row%addWidget(t%source,2)
            t%name=QLineEdit(parent=t%bar)
            call t%name%setObjectName('studioCopyName')
            call t%name%setAccessibleName('New patch name')
            call t%name%setPlaceholderText('Copy name')
            call set_status_hint(t%name,'Enter a unique name for the copy')
            call tool_field(t%name)
            call t%name%setMaximumWidth(220)
            call row%addWidget(t%name,2)
            t%axes=QLabel('',t%bar)
            call t%axes%setTextFormat(Qt_PlainText)
            call row%addWidget(t%axes)
            do i=1,3
                t%offset(i)=tool_number(t%bar,'studioCopyOffset'//xyz(i:i),xyz(i:i)//' offset')
                call t%offset(i)%setMinimumWidth(55)
                call t%offset(i)%setPrefix(xyz(i:i)//' ')
                call t%offset(i)%setSingleStep(0.25_dp)
                call t%offset(i)%setSizePolicy(QSizePolicy_Ignored,QSizePolicy_Fixed)
                call set_status_hint(t%offset(i),'Offset along the working '//xyz(i:i)//' axis')
                call row%addWidget(t%offset(i),1)
            end do
            t%copy=QPushButton('Copy',t%bar)
            call t%copy%setObjectName('studioOffsetCopy')
            call t%copy%setFixedHeight(26)
            call set_status_hint(t%copy,'Create an independent patch at this offset · Enter')
            call studio_style_primary(t%copy)
            call row%addWidget(t%copy)
            call row%addStretch()
            call layout%addWidget(t%bar)
            call t%bar%hide()
            dismiss=QPushButton('',t%bar)
            call dismiss%setAccessibleName('Exit offset copy')
            call set_status_hint(dismiss,'Exit offset copy · Esc')
            call s%strip%add_exit(dismiss,exit_copy)
            call dismiss%clicked%connect(close_copy,s)
            call tool_shortcuts(t%bar,s,close_copy,finish)
            call t%copy%clicked%connect(finish,s)
            call t%geometry%currentIndexChanged%connect(geometry_changed,s)
            call connect_notification(t%source%currentIndexChanged,source_changed,s)
            call connect_notification(t%name%textChanged,name_changed,s)
        end associate
    end subroutine build_copy_bar

    subroutine begin_offset_copy(s,unit)
        type(studio_t),intent(inout) :: s
        integer,intent(in) :: unit
        type(QFontMetrics) :: metrics
        character(:),allocatable :: frame_name
        integer :: kind,i,n

        associate(t=>s%copy_tool)
            if(t%active)call cancel_offset_copy(s)
            t%sources=project_geometry_targets(s%document%show_templates,s%document%patches)
            if(size(t%sources,2)==0)then
                call s%status%showMessage('Create a patch to copy first.',3500)
                return
            end if
            t%stamp=document_undo_stamp(s%document)
            t%document=s%document%document_revision
            t%unit=unit
            t%frame=s%document%frames%current()
            frame_name=s%document%frames%name_at(s%document%frames%active)
            call set_status_hint(t%axes,length_caption('Offset in '//frame_name,unit))
            metrics=QFontMetrics(t%axes%font())
            call t%axes%setText(length_caption(metrics%elidedText(frame_name,Qt_ElideMiddle,92),unit))
            call metrics%delete()
            t%ranks=0
            n=0
            do kind=1,3
                if(.not.any(t%sources(1,:)==kind))cycle
                n=n+1
                t%ranks(n)=kind
                call t%geometry%addItem(trim(geometry_names(kind)))
            end do
            do i=1,3
                call t%offset(i)%setValue(0.0_dp)
            end do
            call t%geometry%setVisible(n>1)
            i=max(1,findloc(t%ranks(:n),s%entity_kind,dim=1))
            call t%geometry%setCurrentIndex(i-1)
            t%active=.true.
            call geometry_changed(i-1,s)
            call sync_tool_row(s)
            call t%name%setFocus()
        end associate
    end subroutine begin_offset_copy

    subroutine geometry_changed(index,data)
        integer,intent(in) :: index
        class(*),intent(inout),optional :: data
        integer :: kind,i

        select type(s=>data)
        type is(studio_t)
            associate(t=>s%copy_tool)
                if(.not.t%active.or.index<0)return
                kind=t%ranks(index+1)
                if(kind==0.or.t%kind==kind)return
                t%kind=0
                call t%source%clear()
                t%variants=pack(t%sources(2,:),t%sources(1,:)==kind)
                do i=1,size(t%variants)
                    call t%source%addItem(single_patch_name(kind,t%variants(i),s%document%patches))
                end do
                i=findloc(t%variants,active_patch_id(kind,s%document%patches),dim=1)
                call t%source%setCurrentIndex(max(0,i-1))
                t%kind=kind
                call source_changed(s)
            end associate
        end select
    end subroutine geometry_changed

    subroutine source_changed(data)
        class(*),intent(inout),optional :: data
        logical :: suggest
        select type(s=>data)
        type is(studio_t)
            associate(t=>s%copy_tool)
                if(t%kind==0)return
                suggest=.true.
                if(allocated(t%suggestion))suggest=t%name%text()==t%suggestion
                t%suggestion=copy_patch_name(t%source%currentText(),s%document%patches)
                if(suggest)then
                    call t%name%setText(t%suggestion)
                    call t%name%setProperty('cursorPosition',0)
                end if
                call set_status_hint(t%source,'Source · '//t%source%currentText())
                call name_changed(s)
            end associate
        end select
    end subroutine source_changed

    subroutine name_changed(data)
        class(*),intent(inout),optional :: data
        select type(s=>data)
        type is(studio_t)
            associate(t=>s%copy_tool)
                call t%copy%setEnabled(t%active.and.len_trim(t%name%text())>0)
            end associate
        end select
    end subroutine name_changed

    logical function read_copy_fields(s,unit,kind,variant,offset) result(valid)
        use forcad, only: coordinate_frame
        type(studio_t),intent(inout) :: s
        integer,intent(in) :: unit
        integer,intent(out) :: kind,variant
        real(dp),intent(out) :: offset(3)
        integer :: i
        type(coordinate_frame) :: frame

        valid=.false.
        associate(t=>s%copy_tool)
            if(.not.t%active.or..not.t%copy%isEnabled())return
            frame=s%document%frames%current()
            if(t%document/=s%document%document_revision.or.t%stamp/=document_undo_stamp(s%document).or. &
                unit/=t%unit.or.any(frame%axes/=t%frame%axes))then
                call cancel_offset_copy(s)
                call s%status%showMessage('The project changed. Start Offset copy again.',5000,warning=.true.)
                return
            end if
            kind=t%kind
            i=t%source%currentIndex()+1
            if(i<1.or.i>size(t%variants))return
            variant=t%variants(i)
            do i=1,3
                if(.not.t%offset(i)%boolProperty('acceptableInput'))then
                    call s%status%showMessage('Enter a valid offset.',3500,warning=.true.)
                    call t%offset(i)%setFocus()
                    return
                end if
                offset(i)=t%offset(i)%value()
            end do
            offset=frame%vector_to_world(model_length(offset,s%document%model_unit,unit))
            valid=.true.
        end associate
    end function read_copy_fields

    subroutine close_copy(data)
        class(*),intent(inout),optional :: data
        select type(s=>data)
        type is(studio_t)
            call cancel_offset_copy(s)
            call s%surface%setFocus()
        end select
    end subroutine close_copy

    subroutine cancel_offset_copy(s)
        type(studio_t),intent(inout) :: s

        associate(t=>s%copy_tool)
            if(.not.t%active)return
            t%active=.false.
            t%kind=0
            call t%geometry%clear()
            call t%source%clear()
            call t%name%clear()
            deallocate(t%sources,t%variants,t%suggestion)
            call sync_tool_row(s)
        end associate
    end subroutine cancel_offset_copy

    function copy_patch_name(source,catalog) result(name)
        character(*),intent(in) :: source
        type(studio_patch_catalog),intent(in) :: catalog
        character(:),allocatable :: name
        character(24) :: number
        integer :: serial,rank,variant

        name=source//' copy'
        serial=1
        candidate: do
            do rank=1,size(geometry_names)
                do variant=1,single_patch_count(rank,catalog)
                    if(single_patch_name(rank,variant,catalog)/=name)cycle
                    serial=serial+1
                    write(number,'(i0)')serial
                    name=source//' copy '//trim(number)
                    cycle candidate
                end do
            end do
            return
        end do candidate
    end function copy_patch_name

end module studio_create_patch
