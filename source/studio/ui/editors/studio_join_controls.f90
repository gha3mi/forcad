module studio_join_controls
    use qt, only: Qt_PlainText,QWidget,QComboBox,QVBoxLayout,QHBoxLayout,QLabel,QLineEdit,QCheckBox,QPushButton,QShortcut,Qt_WidgetWithChildrenShortcut
    use qt_core, only: qt_slot
    use studio_state, only: studio_t,sync_tool_row
    use studio_viewport_interfaces, only: interface_description,interface_sides,interface_hit
    use studio_multipatch_dialog, only: jet_text,read_jet
    use studio_multipatch, only: multipatch_join,multipatch_draft,same_join
    use studio_multipatch_collection, only: save_multipatch,count_multipatches
    use studio_edit_history, only: document_undo_stamp
    use studio_presentation_text, only: integer_text
    use studio_icons, only: line_icon,icon_close
    use studio_signals, only: connect_notification
    use studio_status_hints, only: set_status_hint
    implicit none(type,external)
    private
    public :: build_join_bar,select_join,edit_join,click_interface
contains
    subroutine build_join_bar(s,stack,page,changed)
        type(studio_t),intent(inout),target :: s
        type(QVBoxLayout),intent(inout) :: stack
        type(QWidget),intent(in) :: page
        procedure(qt_slot) :: changed
        type(QHBoxLayout) :: row
        type(QPushButton) :: dismiss
        type(QShortcut) :: escape
        integer :: i

        associate(bar=>s%join_bar)
            bar%row=QWidget(page)
            call bar%row%setObjectName('studioJoinRow')
            call bar%row%setProperty('liveTool',.true.)
            row=QHBoxLayout(bar%row)
            call row%setContentsMargins(8,2,8,2)
            call row%setSpacing(6)
            bar%sides=QLabel('')
            call bar%sides%setObjectName('studioToolCaption')
            call bar%sides%setTextFormat(Qt_PlainText)
            call row%addWidget(bar%sides)
            bar%mode=QComboBox(bar%row)
            call bar%mode%setObjectName('studioJoinMode')
            call bar%mode%setAccessibleName('Continuity family')
            call bar%mode%addItem('Free')
            call bar%mode%addItem('C · Parametric')
            call bar%mode%addItem('G · Geometric')
            call bar%mode%setFixedWidth(136)
            call set_status_hint(bar%mode,'Free leaves the join unconstrained · C parametric · G geometric')
            call connect_notification(bar%mode%currentIndexChanged,changed,s%callback)
            call row%addWidget(bar%mode)
            bar%order=QLineEdit(parent=bar%row)
            call bar%order%setObjectName('studioJoinOrder')
            call bar%order%setFixedWidth(47)
            call bar%order%setAccessibleName('Continuity order')
            call set_status_hint(bar%order,'Continuity order · 0 position, 1 first derivative, 2 second derivative or higher')
            call bar%order%editingFinished%connect(changed,s%callback)
            call row%addWidget(bar%order)
            bar%jet=QLineEdit(parent=bar%row)
            call bar%jet%setFixedWidth(106)
            call bar%jet%setObjectName('studioJoinJet')
            call bar%jet%setAccessibleName('Transition derivatives')
            call bar%jet%setMaxLength(huge(1))
            call set_status_hint(bar%jet,'Transition jet · Enter one normalized derivative per order, separated by spaces')
            call bar%jet%editingFinished%connect(changed,s%callback)
            bar%jet_label=QLabel('Jet')
            call row%addWidget(bar%jet_label)
            call row%addWidget(bar%jet)
            bar%reverse=QCheckBox('Reverse',bar%row)
            call set_status_hint(bar%reverse,'Reverse the tangential direction of the second patch, or both axes on a face')
            call connect_notification(bar%reverse%toggled,changed,s%callback)
            call row%addWidget(bar%reverse)
            bar%swap=QCheckBox('Swap',bar%row)
            call set_status_hint(bar%swap,'Exchange the tangential axes of the second face')
            call connect_notification(bar%swap%toggled,changed,s%callback)
            call row%addWidget(bar%swap)
            do i=1,2
                bar%flip(i)=QCheckBox('Flip '//integer_text(i),bar%row)
                call set_status_hint(bar%flip(i),'Reverse tangential axis '//integer_text(i)//' on the second face before swapping axes')
                call connect_notification(bar%flip(i)%toggled,changed,s%callback)
                call row%addWidget(bar%flip(i))
            end do
            call row%addStretch()
            dismiss=QPushButton('',bar%row)
            call dismiss%setIcon(line_icon(icon_close))
            call dismiss%setFixedWidth(28)
            call dismiss%setAccessibleName('Close join controls')
            call set_status_hint(dismiss,'Close join controls · Esc')
            call dismiss%clicked%connect(dismiss_join,s)
            call row%addWidget(dismiss)
            escape=QShortcut('Esc',bar%row)
            call escape%setContext(Qt_WidgetWithChildrenShortcut)
            call escape%activated%connect(dismiss_join,s)
            call stack%addWidget(bar%row)
        end associate
    end subroutine

    subroutine dismiss_join(data)
        class(*),intent(inout),optional :: data
        select type(s=>data)
        type is(studio_t)
            call select_join(s,0)
        end select
    end subroutine

    logical function click_interface(s,x,y) result(handled)
        use studio_state, only: dp
        type(studio_t),intent(inout) :: s
        real(dp),intent(in) :: x,y
        integer :: hit
        hit=interface_hit(s,x,y)
        handled=hit/=0
        if(.not.handled)return
        associate(view=>s%join_view)
            if(hit<0)then
                view%hover=hit
                view%filter=merge(0,-hit,view%filter==-hit)
                call select_join(s,0)
                call s%surface%update()
            else if(hit>view%stored)then
                call select_join(s,0)
                call s%status%showMessage(interface_description(s,hit)//' · Edit multipatch to define the pair',4500)
            else
                call select_join(s,hit)
                call s%status%showMessage(interface_description(s,hit),3200)
            end if
        end associate
    end function

    subroutine select_join(s,index)
        type(studio_t),intent(inout) :: s
        integer,intent(in) :: index
        integer :: id,kind,i
        id=s%selected_multipatch
        s%join_view%selected=0
        if(index>0.and.id>0.and.id<=count_multipatches(s%document%multipatches).and.id==s%join_view%group)then
            associate(draft=>s%document%multipatches%groups(id)%definition,bar=>s%join_bar)
                if(.not.allocated(draft%joins))return
                if(index>size(draft%joins).or.bar%row%isNull())return
                s%join_view%selected=index
                kind=draft%kind
                bar%updating=.true.
                associate(join=>draft%joins(index))
                    call bar%sides%setText(interface_sides(s,kind,join,.true.))
                    call bar%mode%setCurrentIndex(merge(0,merge(2,1,join%geometric),join%continuity<0))
                    call bar%order%setText(integer_text(max(0,join%continuity)))
                    call bar%order%setVisible(join%continuity>=0)
                    call bar%jet_label%setVisible(join%geometric.and.join%continuity>0)
                    call bar%jet%setVisible(join%geometric.and.join%continuity>0)
                    call bar%jet%setText('')
                    if(allocated(join%reparameterization))call bar%jet%setText(jet_text(join%reparameterization))
                    call bar%reverse%setVisible(kind>=2)
                    call bar%reverse%setChecked(join%reverse)
                    call bar%swap%setVisible(kind==3)
                    call bar%swap%setChecked(join%swap)
                    do i=1,2
                        call bar%flip(i)%setVisible(kind==3)
                        call bar%flip(i)%setChecked(join%flip(i))
                    end do
                end associate
                bar%updating=.false.
            end associate
        end if
        call sync_tool_row(s)
        call s%surface%QWidget%update()
    end subroutine

    subroutine edit_join(s,changed,awaiting_jet,error)
        type(studio_t),intent(inout) :: s
        logical,intent(out) :: changed,awaiting_jet
        character(:),allocatable,intent(out) :: error
        type(multipatch_join) :: request
        type(multipatch_draft) :: draft
        integer :: id,index,mode,order,ios
        character(:),allocatable :: value

        error=''
        changed=.false.
        awaiting_jet=.false.
        if(s%join_bar%updating.or.s%mesh_only)return
        id=s%selected_multipatch
        index=s%join_view%selected
        if(id<=0.or.id/=s%join_view%group.or.index<=0.or.id>count_multipatches(s%document%multipatches))return
        if(s%join_view%stamp/=document_undo_stamp(s%document).or.s%join_view%document/=s%document%document_revision)return
        associate(saved=>s%document%multipatches%groups(id)%definition)
            if(.not.allocated(saved%joins))return
            if(index>size(saved%joins))return
            request=saved%joins(index)
        end associate
        associate(bar=>s%join_bar)
            mode=bar%mode%currentIndex()
            call bar%order%setVisible(mode/=0)
            order=-1
            if(mode/=0)then
                value=trim(adjustl(bar%order%text()))
                error='Enter a nonnegative integer for the continuity order.'
                if(len(value)==0.or.verify(value,'0123456789')/=0)return
                read(value,*,iostat=ios)order
                if(ios/=0)return
                error=''
            end if
            if(allocated(request%reparameterization))deallocate(request%reparameterization)
            call bar%jet_label%setVisible(mode==2.and.order>0)
            call bar%jet%setVisible(mode==2.and.order>0)
            if(mode==2.and.order>0)then
                value=trim(bar%jet%text())
                awaiting_jet=.true.
                if(len(value)==0.and.order==1)value='1'
                if(len(value)==0.and.order==2)value='1 0'
                error='Enter '//integer_text(order)//' finite transition derivatives in order.'
                if(order>len(value))return
                allocate(request%reparameterization(order))
                if(.not.read_jet(value,request%reparameterization))return
                awaiting_jet=.false.
                error=''
            end if
            request%continuity=order
            request%geometric=mode==2
            request%reverse=bar%reverse%isChecked()
            request%swap=bar%swap%isChecked()
            request%flip=[bar%flip(1)%isChecked(),bar%flip(2)%isChecked()]
        end associate
        if(same_join(request,s%document%multipatches%groups(id)%definition%joins(index)))return
        draft=s%document%multipatches%groups(id)%definition
        draft%joins(index)=request
        call save_multipatch(s%document%multipatches,id,draft,error,catalog=s%document%patches,meshes=s%document%meshes)
        changed=len(error)==0
    end subroutine
end module studio_join_controls
