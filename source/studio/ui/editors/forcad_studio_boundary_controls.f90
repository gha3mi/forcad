module forcad_studio_boundary_controls
    use qt, only: QWidget,QHBoxLayout,QVBoxLayout,QLabel,QLineEdit,QComboBox,QCheckBox,QPushButton,QSizePolicy_Ignored,QSizePolicy_Fixed
    use qt_core, only: qt_slot
    use forcad_studio_tool_style, only: tool_row,tool_field,tool_shortcuts,exit_fill
    use forcad_studio_theme, only: studio_style_primary
    use fordebug, only: debug
    use forcad_studio_diagnostics, only: clear_studio_diagnostic
    use forcad_studio_signals, only: connect_notification
    use forcad_studio_status_hints, only: set_status_hint
    use forcad_studio_state, only: studio_t,sync_tool_row
    use forcad_studio_edit_history, only: document_undo_stamp
    use forcad_studio_selection, only: selection_target_t
    use forcad_studio_construction, only: construction_choices,construction_target_label,next_primitive_name
    use forcad_studio_boundary_ops, only: boundary_label,boundary_side_label,boundary_input_count,boundary_input_rank, &
        publish_boundary_feature,annotate_boundary_draft
    use forcad_studio_create_draft, only: construction_draft,prepare_single_draft
    use forcad_core, only: rk
    use forcad_studio_core_transforms, only: studio_native_patch
    use forcad_studio_core_assembly, only: multipatch_join
    use forcad_studio_labels, only: integer_text
    implicit none(type,external)
    private
    public :: build_fill_bar,begin_boundary_fill,prepare_boundary_fill,close_fill
contains
    subroutine build_fill_bar(s,layout,parent,finish)
        type(studio_t),intent(inout),target :: s
        type(QVBoxLayout),intent(inout) :: layout
        type(QWidget),intent(in) :: parent
        procedure(qt_slot) :: finish
        type(QHBoxLayout) :: row
        type(QLabel) :: label
        type(QPushButton) :: dismiss

        associate(t=>s%fill_tool)
            t%bar=QWidget(parent)
            call t%bar%setObjectName('studioFillBar')
            call t%bar%setProperty('liveTool',.true.)
            row=QHBoxLayout(t%bar)
            call tool_row(row)
            t%automatic=QCheckBox('Auto match',t%bar)
            call t%automatic%setObjectName('studioFillOrder')
            call set_status_hint(t%automatic,'The first boundary sets U min. Clear to assign every side in parameter order.')
            call row%addWidget(t%automatic)
            label=QLabel('Name',t%bar)
            call row%addWidget(label)
            t%name=QLineEdit(parent=t%bar)
            call t%name%setAccessibleName('New patch name')
            call tool_field(t%name)
            call t%name%setMinimumWidth(108)
            call t%name%setMaximumWidth(150)
            call row%addWidget(t%name,1)
            t%side=QComboBox(t%bar)
            call t%side%setObjectName('studioFillBoundary')
            call t%side%setAccessibleName('Boundary to assign')
            call set_status_hint(t%side,'Choose the boundary to review or replace')
            call row%addWidget(t%side)
            t%source=QComboBox(t%bar)
            call t%source%setObjectName('studioFillSource')
            call t%source%setSizePolicy(QSizePolicy_Ignored,QSizePolicy_Fixed)
            call t%source%setMinimumWidth(118)
            call t%source%setMaximumWidth(360)
            call row%addWidget(t%source,2)
            call t%side%currentIndexChanged%connect(show_boundary,s)
            call t%source%currentIndexChanged%connect(assign_boundary,s)
            t%create=QPushButton('Create',t%bar)
            call t%create%setObjectName('studioFillCreate')
            call t%create%setFixedHeight(26)
            call studio_style_primary(t%create)
            call row%addWidget(t%create)
            call row%addStretch()
            call layout%addWidget(t%bar)
            call t%bar%hide()
            dismiss=QPushButton('',t%bar)
            call dismiss%setAccessibleName('Exit boundary fill')
            call set_status_hint(dismiss,'Exit boundary fill · Esc')
            call s%strip%add_exit(dismiss,exit_fill)
            call dismiss%clicked%connect(close_fill,s)
            call tool_shortcuts(t%bar,s,close_fill,finish)
            call t%create%clicked%connect(finish,s)
            call t%automatic%toggled%connect(change_order,s)
            call connect_notification(t%name%textChanged,validate_fill,s)
        end associate
    end subroutine build_fill_bar

    subroutine begin_boundary_fill(s,mode)
        type(studio_t),intent(inout) :: s
        integer,intent(in) :: mode
        type(selection_target_t),allocatable :: options(:)
        character(:),allocatable :: caption
        integer :: i,j,pos

        associate(t=>s%fill_tool,catalog=>s%document%patches)
            if(t%active)call close_fill(s)
            options=construction_choices(catalog,s%selection,merge(1,3,s%document%show_templates),boundary_input_rank(mode))
            t%n=boundary_input_count(mode)
            if(size(options)<t%n)then
                caption='Choose four curves or edges for a surface.'
                if(mode==2)caption='Choose six surfaces or faces for a volume.'
                call s%status%showMessage(caption,5000,warning=.true.)
                return
            end if
            call move_alloc(options,t%available)
            t%document=s%document%document_revision
            t%stamp=document_undo_stamp(s%document)
            t%mode=mode
            do j=1,size(t%available)
                caption=construction_target_label(catalog,t%available(j))
                ! Keep the distinguishing edge or face number visible on narrow screens.
                pos=index(caption,' · ',back=.true.)
                if(t%available(j)%feature/=0.and.pos>0)caption=caption(pos+len(' · '):)//' · '//caption(:pos-1)
                call t%source%addItem(caption)
            end do
            t%picks(:t%n)=[(i,i=1,t%n)]
            call t%automatic%setChecked(.true.)
            call t%name%setText(next_primitive_name(trim(boundary_label(mode)),catalog))
            t%active=.true.
            call change_order(.true.,s)
            call sync_tool_row(s)
            call t%name%setProperty('cursorPosition',0)
            call t%name%setFocus()
        end associate
    end subroutine begin_boundary_fill

    subroutine change_order(automatic,data)
        logical,intent(in) :: automatic
        class(*),optional,intent(inout) :: data
        integer :: i,index

        select type(s=>data)
        type is(studio_t)
            associate(t=>s%fill_tool)
                if(.not.t%active)return
                call clear_studio_diagnostic(s,'fill')
                index=max(0,t%side%currentIndex())
                call t%side%clear()
                do i=1,t%n
                    if(automatic.and.i>1)then
                        call t%side%addItem('Input '//integer_text(i))
                    else
                        call t%side%addItem(trim(boundary_side_label(i)))
                    end if
                end do
                call t%side%setCurrentIndex(index)
            end associate
        end select
    end subroutine

    ! A single source list serves all four or six boundaries, even on large projects.
    subroutine show_boundary(index,data)
        integer,intent(in) :: index
        class(*),optional,intent(inout) :: data
        select type(s=>data)
        type is(studio_t)
            associate(t=>s%fill_tool)
                if(.not.t%active.or.index<0)return
                call t%source%setAccessibleName(t%side%currentText())
                call t%source%setCurrentIndex(t%picks(index+1)-1)
                call validate_fill(s)
            end associate
        end select
    end subroutine

    subroutine assign_boundary(index,data)
        integer,intent(in) :: index
        class(*),optional,intent(inout) :: data
        integer :: side
        select type(s=>data)
        type is(studio_t)
            associate(t=>s%fill_tool)
                if(.not.t%active.or.index<0)return
                side=t%side%currentIndex()+1
                if(side<1.or.side>t%n)return
                if(t%picks(side)==index+1)return
                call clear_studio_diagnostic(s,'fill')
                t%picks(side)=index+1
                call validate_fill(s)
            end associate
        end select
    end subroutine

    subroutine validate_fill(data)
        class(*),optional,intent(inout) :: data
        integer :: i,other

        select type(s=>data)
        type is(studio_t)
            associate(t=>s%fill_tool)
                if(.not.t%active)return
                call set_status_hint(t%source,t%side%currentText()//' · '//t%source%currentText())
                do i=2,t%n
                    other=findloc(t%picks(:i-1),t%picks(i),dim=1)
                    if(other==0)cycle
                    call t%create%setEnabled(.false.)
                    call s%status%showMessage('Choose different boundaries for '//t%side%itemText(other-1)// &
                        ' and '//t%side%itemText(i-1),4000,warning=.true.)
                    return
                end do
                call t%create%setEnabled(len_trim(t%name%text())>0)
                call set_status_hint(t%create,'Create the patch from these boundaries · Enter')
            end associate
        end select
    end subroutine

    subroutine prepare_boundary_fill(s,draft,error,diagnostic)
        type(debug),optional,intent(out) :: diagnostic
        type(studio_t),intent(inout) :: s
        type(construction_draft),allocatable,intent(out) :: draft
        character(:),allocatable,intent(out) :: error
        type(selection_target_t),allocatable :: selected(:)
        type(studio_native_patch) :: candidate
        integer :: created,kind,side_sources(6),side_axes(2,6)
        character(:),allocatable :: name

        associate(t=>s%fill_tool)
            error=''
            if(.not.t%active)return
            if(t%document/=s%document%document_revision.or.t%stamp/=document_undo_stamp(s%document))then
                call close_fill(s)
                error='The project changed. Start the boundary fill again.'
                return
            end if
            if(.not.t%create%isEnabled())then
                error='Enter a name and choose distinct boundaries.'
                return
            end if
            selected=t%available(t%picks(:t%n))
            name=trim(adjustl(t%name%text()))
            call publish_boundary_feature(s%document%patches,t%mode,selected,0,0.0_rk,name,kind,created,error, &
                auto_arrange=t%automatic%isChecked(),side_sources=side_sources,side_axes=side_axes,candidate=candidate,diagnostic=diagnostic)
            if(len(error)==0)call prepare_single_draft(draft,candidate,name,0,multipatch_join(),error)
            if(len(error)==0)call annotate_boundary_draft(draft,t%mode,side_sources,side_axes)
        end associate
    end subroutine prepare_boundary_fill

    subroutine close_fill(data)
        class(*),optional,intent(inout) :: data

        select type(s=>data)
        type is(studio_t)
            associate(t=>s%fill_tool)
                if(.not.t%active)return
                call clear_studio_diagnostic(s,'fill')
                t%active=.false.
                call t%side%clear()
                call t%source%clear()
                deallocate(t%available)
                call sync_tool_row(s)
                call s%surface%setFocus()
            end associate
        end select
    end subroutine close_fill
end module forcad_studio_boundary_controls
