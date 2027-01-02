module forcad_studio_viewport_deform
    use forcad_render, only: camera_t => camera
    use fordebug, only: debug
    use forcad_studio_diagnostics, only: show_studio_diagnostic,clear_studio_diagnostic
    use forcad_studio_signals, only: connect_notification
    use qt, only: QWidget,QVBoxLayout,QHBoxLayout,QRegularExpressionValidator,QSpinBox,QLineEdit,QComboBox, &
        QLabel,QPushButton,QCheckBox,QTimer,QShortcut,Qt_WidgetWithChildrenShortcut, &
        QPainter,QColor,QPen,QFontMetrics,Qt_ElideMiddle
    use forcad_core, only: rk, frame_t => frame
    use forcad_studio_deform_edit, only: can_link_lattice,preview_deformation_edit,edit_lattice_structure,pin_geometry_control
    use forcad_studio_state, only: studio_t,viewport_deformation_editor,sync_tool_row,callback_workspace
    use forcad_studio_tool_style, only: tool_row,tool_field,exit_deformation
    use qt_core, only: qt_slot
    use forcad_studio_icons,only: line_icon,icon_degree_reduce,icon_degree_elevate,icon_knot_values,icon_domain_panel
    use forcad_studio_status_hints,only: set_status_hint
    use forcad_studio_parameter_editor, only: parameter_number_pattern,parse_parameter_number
    use forcad_studio_units, only: display_length,model_length,length_caption
    use forcad_studio_labels, only: integer_text,number_text
    use forcad_studio_viewport_camera, only: prepare_camera,fit_viewport_bounds
    use forcad_studio_viewport_shapes, only: paint_tensor_lines,draw_dot
    use forcad_studio_viewport_transform, only: screen_drag_offset,paint_frame_axes
    implicit none(type,external)
    private
    public :: build_deformation_controls,open_deformation_controls,close_deformation_controls,paint_lattice,press_lattice,drag_lattice

    integer,parameter,public :: linked_lattice_page=3
    public :: finish_lattice_drag,sync_lattice_preview,cancel_lattice_drag,resize_lattice_fields

contains
    subroutine build_deformation_controls(s,layout,parent,commit)
        type(studio_t),intent(inout),target :: s
        type(QVBoxLayout),intent(inout) :: layout
        type(QWidget),intent(in) :: parent
        procedure(qt_slot) :: commit
        type(QWidget) :: page
        type(QHBoxLayout) :: body,row
        type(QPushButton) :: button
        type(QShortcut) :: escape
        integer :: i
        character(*),parameter :: xyz='XYZ',uvw='UVW'
        s%callback%workspace=>s
        associate(e=>s%deformation)
            e%commit=>commit
            e%panel=QWidget(parent)
            ! A deferred fit must not outlive its editor or the host window.
            e%frame_timer = QTimer(e%panel)
            call e%frame_timer%setSingleShot(.true.)
            call e%frame_timer%timeout%connect(frame_lattice, s%callback)
            call e%panel%setObjectName('studioDeformationControls')
            call e%panel%setProperty('liveTool',.true.)
            body=QHBoxLayout(e%panel)
            call tool_row(body)
            e%page=QComboBox()
            call e%page%setObjectName('studioDeformationPage')
            call e%page%setAccessibleName('Control lattice properties')
            call e%page%addItem('Handles')
            call e%page%addItem('Knots')
            call e%page%addItem('Domain')
            call e%page%addItem('Linked offsets')
            call set_status_hint(e%page,'Edit lattice handles, knots and degree, or the parameter domain')
            call body%addWidget(e%page)
            e%decimal=QRegularExpressionValidator(parameter_number_pattern,e%panel)
            e%axis=QComboBox()
            call e%axis%setAccessibleName('Lattice parameter direction')
            call set_status_hint(e%axis,'Choose the lattice direction to edit')
            call e%axis%setObjectName('studioLatticeAxis')
            do i=1,3
                call e%axis%addItem(uvw(i:i))
            end do
            call body%addWidget(e%axis)
            call add_page(1)
            e%index=QSpinBox()
            call e%index%setObjectName('studioLatticeHandle')
            call e%index%setPrefix('#')
            call e%index%setAccessibleName('Lattice handle')
            call set_status_hint(e%index,'Select a lattice handle by number or click it in the viewport')
            call row%addWidget(e%index)
            e%mode=QComboBox()
            call e%mode%setAccessibleName('Handles to move')
            call set_status_hint(e%mode,'Move one handle or its entire row in the chosen lattice direction')
            call e%mode%addItem('Single')
            do i=1,3
                call e%mode%addItem(uvw(i:i)//' row')
            end do
            call row%addWidget(e%mode)
            e%coordinates=QComboBox()
            call e%coordinates%setObjectName('studioLatticeCoordinates')
            call e%coordinates%setAccessibleName('Handle coordinates')
            call row%addWidget(e%coordinates)
            do i=1,4
                if(i<=3)then
                    call numeric_field(e%field(i),xyz(i:i),row)
                else
                    call numeric_field(e%field(i),'Weight',row)
                    call set_status_hint(e%field(i),'Positive weight of the selected handle · Enter to finish')
                end if
                call e%field(i)%setObjectName('studioLatticeField'//integer_text(i))
                call connect_notification(e%field(i)%textChanged,edit_number,s)
                call e%field(i)%returnPressed%connect(keep_editing,s)
            end do
            e%drag_constraint=QComboBox()
            call e%drag_constraint%setObjectName('studioLatticeDragConstraint')
            call e%drag_constraint%setAccessibleName('Drag along a coordinate axis')
            call set_status_hint(e%drag_constraint,'Drag freely or constrain movement to one coordinate axis')
            call e%drag_constraint%addItem('Free')
            do i=1,3
                call e%drag_constraint%addItem('Lock '//xyz(i:i))
            end do
            call row%addWidget(e%drag_constraint)
            e%pin=QCheckBox('Pin')
            call e%pin%setAccessibleName('Pin controls')
            call set_status_hint(e%pin,'Pick a geometry control point to pin or release it.')
            call row%addWidget(e%pin)
            e%linked_copy=QPushButton('Create copy')
            call e%linked_copy%setObjectName('studioLinkedLattice')
            call set_status_hint(e%linked_copy,'Create a linked copy using local offsets and a positive weight')
            call e%linked_copy%clicked%connect(keep_editing,s)
            call row%addWidget(e%linked_copy)

            call add_page(2)
            e%degree=QLabel('')
            call e%degree%setObjectName('studioLatticeDegree')
            call row%addWidget(e%degree)
            call action('Reduce degree',icon_degree_reduce,reduce)
            call action('Elevate degree',icon_degree_elevate,elevate)
            e%knots=QComboBox()
            call e%knots%setAccessibleName('Stored knots and multiplicities')
            call set_status_hint(e%knots,'Select a stored knot · The count after × is its multiplicity')
            call e%knots%setMinimumWidth(118)
            call e%knots%setMaximumWidth(160)
            call row%addWidget(e%knots)
            call numeric_field(e%knot,'Knot',row)
            call set_status_hint(e%knot,'Enter the value to insert or remove, or a new value for the selected knot')
            call action('Remove knot',66,remove_knot)
            call action('Insert knot',65,insert_knot)
            call action('Move knot',icon_knot_values,move_knot)
            call numeric_field(e%tolerance,'Tol.',row)
            call e%tolerance%setMinimumWidth(80)

            call add_page(3)
            call numeric_field(e%bounds(1),'From',row)
            call numeric_field(e%bounds(2),'To',row)
            call set_status_hint(e%bounds(1),'Lower bound of the lattice parameter domain')
            call set_status_hint(e%bounds(2),'Upper bound of the lattice parameter domain')
            call action('Set domain',icon_domain_panel,set_domain)
            call body%addStretch()
            button=QPushButton('')
            call button%setAccessibleName('Exit deformation')
            call set_status_hint(button,'Exit deformation · Esc')
            call button%clicked%connect(exit_lattice,s)
            call s%strip%add_exit(button,exit_deformation)
            escape=QShortcut('Esc',e%panel)
            call escape%setContext(Qt_WidgetWithChildrenShortcut)
            call escape%activated%connect(exit_lattice,s)
            call e%pin%toggled%connect(pin_mode,s)
            call e%index%valueChanged%connect(select_handle,s)
            call e%axis%currentIndexChanged%connect(axis_changed,s)
            call e%coordinates%currentIndexChanged%connect(coordinates_changed,s)
            call e%drag_constraint%currentIndexChanged%connect(constraint_changed,s)
            call e%knots%currentIndexChanged%connect(pick_knot,s)
            call e%page%currentIndexChanged%connect(page_changed,s)
            call layout%addWidget(e%panel)
            call e%panel%hide()
        end associate
    contains
        subroutine add_page(index)
            integer,intent(in) :: index
            page=QWidget()
            row=QHBoxLayout(page)
            call row%setContentsMargins(0,0,0,0)
            call row%setSpacing(4)
            s%deformation%sections(index)=page
            call body%addWidget(page)
        end subroutine

        subroutine action(name,icon,handler)
            character(*),intent(in) :: name
            integer,intent(in) :: icon
            procedure(qt_slot) :: handler
            button=QPushButton('')
            call button%setIcon(line_icon(icon))
            call button%setAccessibleName(name)
            call set_status_hint(button,name)
            call button%setFixedSize(30,26)
            call button%clicked%connect(handler,s)
            call row%addWidget(button)
        end subroutine
    end subroutine

    subroutine numeric_field(field,label,row)
        type(QLineEdit),intent(out) :: field
        character(*),intent(in) :: label
        type(QHBoxLayout),intent(inout) :: row
        call row%addWidget(QLabel(label))
        field=QLineEdit()
        call field%setAccessibleName(label)
        call tool_field(field)
        call row%addWidget(field,1)
    end subroutine

    subroutine resize_lattice_fields(s)
        type(studio_t),intent(inout) :: s
        type(QFontMetrics) :: metrics
        character(:),allocatable :: text
        integer :: width,choice,i
        logical :: changing

        associate(e=>s%deformation)
            if(.not.allocated(e%draft).or.e%coordinates%isNull())return
            width=s%window%width()
            metrics=QFontMetrics(e%coordinates%font())
            text=metrics%elidedText(e%draft%frame_name,Qt_ElideMiddle,min(280,max(58,width-854)))
            call metrics%delete()
            if(width<940.and.e%draft%frame_name/='World')text='Local'
            call e%index%setMaximumWidth(merge(56,96,width<900))
            do i=1,4
                call e%field(i)%setMinimumWidth(merge(44,54,width<900))
            end do
            if(e%coordinates%itemText(0)/=text)then
                choice=max(0,e%coordinates%currentIndex())
                changing=e%sync
                e%sync=.true.
                call e%coordinates%clear()
                call e%coordinates%addItem(text)
                if(e%draft%frame_name/='World')call e%coordinates%addItem('World')
                call e%coordinates%setCurrentIndex(choice)
                e%sync=changing
            end if
            call e%coordinates%setFixedWidth(max(e%coordinates%textWidth('World'),e%coordinates%textWidth(text))+36)
            call e%coordinates%setVisible(e%page%currentIndex()/=linked_lattice_page.and. &
                (width>=900.or.e%coordinates%count()>1))
        end associate
    end subroutine

    subroutine open_deformation_controls(s,name,unit)
        type(studio_t),intent(inout),target :: s
        character(*),intent(in) :: name
        integer,intent(in) :: unit
        associate(e=>s%deformation)
            e%sync=.true.
            e%unit=unit
            e%revision=e%revision+1
            e%target=name
            e%active=1
            e%drag=.false.
            e%evaluated=.true.
            e%drag_changed=.false.
            call e%panel%setAccessibleName('Control lattice for '//name)
            call e%page%setCurrentIndex(0)
            call e%sections(1)%show()
            call e%pin%show()
            call e%drag_constraint%show()
            call e%linked_copy%hide()
            call e%sections(2)%hide()
            call e%sections(3)%hide()
            call e%axis%setCurrentIndex(0)
            call e%axis%hide()
            call e%mode%setCurrentIndex(0)
            call e%coordinates%clear()
            call resize_lattice_fields(s)
            call coordinate_hints(e)
            call e%drag_constraint%setCurrentIndex(0)
            call e%pin%setChecked(.false.)
            call e%tolerance%setText(number_text(display_length(1.0e-10_rk,s%document%model_unit,unit)))
            call e%tolerance%setProperty('cursorPosition',0)
            call e%tolerance%setAccessibleName(length_caption('Removal and reduction tolerance',unit))
            call set_status_hint(e%tolerance,length_caption('Tolerance for knot removal and degree reduction',unit))
            e%ready=.true.
            call load_handles(s)
            call sync_structure(s,.true.)
            call sync_tool_row(s)
            call e%frame_timer%start(0)
            call s%surface%setFocus()
            call s%surface%QtfWidget%update()
            call s%status%showMessage('Deform · '//name//' · Drag a gold handle or choose a property.',4500)
        end associate
    end subroutine

    subroutine coordinate_hints(e)
        type(viewport_deformation_editor),intent(inout) :: e
        character(*),parameter :: xyz='XYZ'
        character(:),allocatable :: frame_name
        integer :: i
        frame_name=e%draft%frame_name
        if(e%coordinates%currentIndex()/=0)frame_name='World'
        call set_status_hint(e%coordinates,length_caption('Handle coordinates · '//frame_name,e%unit))
        do i=1,3
            call set_status_hint(e%field(i),length_caption(frame_name//' · '//xyz(i:i),e%unit)//' · Enter to finish')
        end do
    end subroutine

    subroutine frame_lattice(data)
        class(*),optional,intent(inout) :: data
        type(studio_t), pointer :: s

        s => callback_workspace(data)
        if (.not. associated(s)) return
        if (.not. allocated(s%deformation%draft)) return
        call fit_viewport_bounds(s,minval(s%deformation%handles,dim=1),maxval(s%deformation%handles,dim=1),.true.)
        call s%surface%update()
    end subroutine

    subroutine close_deformation_controls(s)
        type(studio_t),intent(inout) :: s
        associate(e=>s%deformation)
            if(.not.allocated(e%draft))return
            if (.not. e%frame_timer%isNull()) call e%frame_timer%stop()
            call clear_studio_diagnostic(s,'deform')
            e%sync=.true.
            e%drag=.false.
            e%revision=e%revision+1
            if(allocated(e%drag_start))deallocate(e%drag_start)
            e%ready=.false.
            deallocate(e%draft,e%target)
            if(allocated(e%handles))deallocate(e%handles,e%weights)
            if(allocated(e%knot_values))deallocate(e%knot_values)
            call sync_tool_row(s)
            call s%surface%update()
        end associate
    end subroutine

    subroutine sync_lattice_preview(s)
        type(studio_t),intent(inout) :: s
        s%deformation%revision=s%deformation%revision+1
        s%deformation%evaluated=.false.
        call load_handles(s)
        call sync_structure(s,.false.)
        call s%surface%update()
    end subroutine

    subroutine load_handles(s)
        type(studio_t),intent(inout) :: s
        associate(e=>s%deformation)
            e%sync=.true.
            e%handles=e%draft%lattice%volume%control_points()
            call load_weights(e)
            e%active=min(e%active,size(e%handles,1))
            call e%index%setRange(1,size(e%handles,1))
            call sync_fields(s)
        end associate
    end subroutine

    subroutine load_weights(e)
        type(viewport_deformation_editor),intent(inout) :: e
        e%weights=e%draft%lattice%volume%stored_weights()
        if(size(e%weights)==0)then
            deallocate(e%weights)
            allocate(e%weights(size(e%handles,1)),source=1.0_rk)
        end if
    end subroutine

    function handle_frame(e) result(frame)
        type(viewport_deformation_editor),intent(in) :: e
        type(frame_t) :: frame
        if(e%coordinates%currentIndex()==0)frame=e%draft%lattice%frame()
    end function

    subroutine coordinates_changed(i,data)
        integer,intent(in) :: i
        class(*),optional,intent(inout) :: data
        select type(s=>data)
        type is(studio_t)
            associate(e=>s%deformation)
                if(e%sync.or.i<0.or..not.allocated(e%draft))return
                e%drag=.false.
                call coordinate_hints(e)
                call sync_fields(s)
                call s%surface%QtfWidget%update()
            end associate
        end select
    end subroutine

    subroutine constraint_changed(i,data)
        integer,intent(in) :: i
        class(*),optional,intent(inout) :: data
        select type(s=>data)
        type is(studio_t)
            if(s%deformation%sync.or.i<0.or..not.allocated(s%deformation%draft))return
            s%deformation%drag=.false.
            call s%surface%QtfWidget%update()
        end select
    end subroutine

    subroutine sync_structure(s,reset_value)
        type(studio_t),intent(inout) :: s
        logical,intent(in) :: reset_value
        real(rk),allocatable :: knots(:)
        integer :: axis,i,j,n,degree,idx
        real(rk) :: current
        associate(e=>s%deformation)
            e%sync=.true.
            axis=1+e%axis%currentIndex()
            knots=e%draft%lattice%volume%knots(axis)
            degree=e%draft%lattice%volume%degree(axis)
            call e%degree%setText('Degree '//integer_text(degree))
            call set_status_hint(e%degree,integer_text(e%draft%lattice%volume%control_count(axis))//' handles along the selected direction')
            call e%bounds(1)%setText(number_text(knots(1)))
            call e%bounds(2)%setText(number_text(knots(size(knots))))
            call e%bounds(1)%setProperty('cursorPosition',0)
            call e%bounds(2)%setProperty('cursorPosition',0)
            if(.not.parse_parameter_number(e%decimal,e%knot%text(),current).or.reset_value)then
                current=knots(1)*0.5_rk+knots(size(knots))*0.5_rk
                call e%knot%setText(number_text(current))
                call e%knot%setProperty('cursorPosition',0)
            end if
            call e%knots%clear()
            call e%knots%addItem('Stored knots')
            e%knot_values=knots
            i=1
            n=0
            idx=0
            do while(i<=size(knots))
                j=i+1
                do while(j<=size(knots))
                    if(knots(j)/=knots(i))exit
                    j=j+1
                end do
                n=n+1
                e%knot_values(n)=knots(i)
                call e%knots%addItem(number_text(knots(i))//'  × '//integer_text(j-i))
                if(knots(i)==current)idx=n
                i=j
            end do
            call e%knots%setCurrentIndex(idx)
            e%sync=.false.
        end associate
    end subroutine

    recursive subroutine page_changed(i,data)
        integer,intent(in) :: i
        class(*),optional,intent(inout) :: data
        integer :: j
        logical :: linked
        select type(s=>data)
        type is(studio_t)
            associate(e=>s%deformation)
                if(e%sync.or..not.allocated(e%draft))return
                linked=i==linked_lattice_page
                if(linked)then
                    if(.not.can_link_lattice(s%document,e%draft))then
                        e%sync=.true.
                        call e%page%setCurrentIndex(0)
                        e%sync=.false.
                        call s%status%showMessage('Linked offsets need a fresh lattice on one linked patch without pins.',5000)
                        call e%sections(1)%show()
                        call e%sections(2)%hide()
                        call e%sections(3)%hide()
                        call e%axis%hide()
                        return
                    end if
                    e%sync=.true.
                    call e%pin%setChecked(.false.)
                    call e%drag_constraint%setCurrentIndex(0)
                    do j=1,3
                        call e%field(j)%setText('0')
                        call set_status_hint(e%field(j),length_caption('Offset · '//e%draft%frame_name,e%unit)//' · Value or expression')
                    end do
                    call e%field(4)%setText('1')
                    e%ready=.true.
                    e%sync=.false.
                else if(e%linked_copy%isVisible())then
                    call sync_fields(s)
                    call coordinate_hints(e)
                end if
                call e%sections(1)%setVisible(i==0.or.linked)
                call e%sections(2)%setVisible(i==1)
                call e%sections(3)%setVisible(i==2)
                call e%axis%setVisible(i==1.or.i==2)
                call e%linked_copy%setVisible(linked)
                call e%pin%setVisible(.not.linked)
                call e%drag_constraint%setVisible(.not.linked)
                call resize_lattice_fields(s)
                call s%strip%scroll%setValue(0)
            end associate
        end select
    end subroutine

    subroutine axis_changed(i,data)
        integer,intent(in) :: i
        class(*),optional,intent(inout) :: data
        select type(s=>data)
        type is(studio_t)
            if(s%deformation%sync.or.i<0.or..not.allocated(s%deformation%draft))return
            call sync_structure(s,.true.)
        end select
    end subroutine

    subroutine pick_knot(i,data)
        integer,intent(in) :: i
        class(*),optional,intent(inout) :: data
        select type(s=>data)
        type is(studio_t)
            if(s%deformation%sync.or.i<1.or..not.allocated(s%deformation%draft))return
            call s%deformation%knot%setText(number_text(s%deformation%knot_values(i)))
            call s%deformation%knot%setProperty('cursorPosition',0)
        end select
    end subroutine

    subroutine change_structure(data,operation)
        type(debug) :: issue
        class(*),optional,intent(inout) :: data
        character(*),intent(in) :: operation
        character(:),allocatable :: error
        real(rk) :: value,upper,tol,prior(3)
        integer :: i
        logical :: valid
        select type(s=>data)
        type is(studio_t)
            associate(e=>s%deformation)
                if(.not.allocated(e%draft))return
                prior=e%handles(e%active,:)
                value=0.0_rk
                upper=0.0_rk
                tol=0.0_rk
                select case(operation)
                case('domain')
                    valid=parse_parameter_number(e%decimal,e%bounds(1)%text(),value)
                    if(valid)valid=parse_parameter_number(e%decimal,e%bounds(2)%text(),upper)
                    if(.not.valid)then
                        call s%status%showMessage('Enter two finite lattice domain bounds.',4500)
                        return
                    end if
                case('insert','remove','move')
                    if(.not.parse_parameter_number(e%decimal,e%knot%text(),value))then
                        call s%status%showMessage('Enter a finite knot value.',4500)
                        return
                    end if
                    if(operation=='move')then
                        i=e%knots%currentIndex()
                        if(i<1)then
                            call s%status%showMessage('Select the interior knot to move from Stored knots.',4500)
                            return
                        end if
                        upper=value
                        value=e%knot_values(i)
                    end if
                case('elevate','reduce')
                    continue
                case default
                    return
                end select
                if(operation=='remove'.or.operation=='reduce')then
                    valid=parse_parameter_number(e%decimal,e%tolerance%text(),tol)
                    if(.not.valid.or.tol<0.0_rk)then
                        call s%status%showMessage('Enter a finite, nonnegative tolerance.',4500)
                        return
                    end if
                    tol=model_length(tol,s%document%model_unit,e%unit)
                end if
                call edit_lattice_structure(e%draft,operation,e%axis%currentIndex()+1,error,value,tol,upper,issue)
                call show_studio_diagnostic(s,issue,5000,'deform')
                if(.not.issue%ok)return
                if(len(error)>0)then
                    call s%status%showMessage(error,5000,warning=.true.)
                    return
                end if
                e%revision=e%revision+1
                call load_handles(s)
                e%active=minloc([(norm2(e%handles(i,:)-prior),i=1,size(e%handles,1))],dim=1)
                call sync_fields(s)
                call sync_structure(s,operation=='domain')
                e%evaluated=.true.
                call keep_editing(s)
                call s%surface%update()
            end associate
        end select
    end subroutine

    subroutine insert_knot(data)
        class(*),optional,intent(inout) :: data
        call change_structure(data,'insert')
    end subroutine

    subroutine remove_knot(data)
        class(*),optional,intent(inout) :: data
        call change_structure(data,'remove')
    end subroutine

    subroutine elevate(data)
        class(*),optional,intent(inout) :: data
        call change_structure(data,'elevate')
    end subroutine

    subroutine reduce(data)
        class(*),optional,intent(inout) :: data
        call change_structure(data,'reduce')
    end subroutine

    subroutine move_knot(data)
        class(*),optional,intent(inout) :: data
        call change_structure(data,'move')
    end subroutine

    subroutine set_domain(data)
        class(*),optional,intent(inout) :: data
        call change_structure(data,'domain')
    end subroutine

    recursive subroutine sync_fields(s)
        type(studio_t),intent(inout) :: s
        real(rk) :: xyz(3)
        integer :: d
        associate(e=>s%deformation)
            e%sync=.true.
            call e%index%setValue(e%active)
            if(e%page%currentIndex()==linked_lattice_page)then
                e%sync=.false.
                return
            end if
            xyz=e%draft%lattice%handle_position(e%active,handle_frame(e))
            do d=1,3
                e%displayed(d)=display_length(xyz(d),s%document%model_unit,e%unit)
                call e%field(d)%setText(number_text(e%displayed(d)))
                call e%field(d)%setProperty('cursorPosition',0)
            end do
            e%displayed(4)=e%weights(e%active)
            call e%field(4)%setText(number_text(e%displayed(4)))
            call e%field(4)%setProperty('cursorPosition',0)
            e%ready=.true.
            e%sync=.false.
        end associate
    end subroutine

    recursive subroutine select_handle(i,data)
        integer,intent(in) :: i
        class(*),optional,intent(inout) :: data
        select type(s=>data)
        type is(studio_t)
            associate(e=>s%deformation)
                if(e%sync)return
                e%active=i
                call sync_fields(s)
                call s%surface%QtfWidget%update()
            end associate
        end select
    end subroutine

    subroutine change_handles(s,delta,frame,weight)
        type(studio_t),intent(inout) :: s
        type(frame_t),intent(in) :: frame
        real(rk),intent(in) :: delta(3)
        real(rk),optional,intent(in) :: weight
        type(debug) :: issue
        character(:),allocatable :: error
        associate(e=>s%deformation)
            call e%draft%lattice%edit_handle(e%active,error,row=e%mode%currentIndex(),offset=delta,weight=weight, &
                frame=frame,diagnostic=issue)
            if(len(error)>0)then
                e%ready=.false.
                call show_studio_diagnostic(s,issue,5000,'deform')
                return
            end if
            if(any(delta/=0.0_rk))then
                if(e%mode%currentIndex()==0)then
                    e%handles(e%active,:)=e%draft%lattice%handle_position(e%active)
                else
                    e%handles=e%draft%lattice%volume%control_points()
                end if
            end if
            if(present(weight))call load_weights(e)
            call refresh(s)
            if(e%drag.and.e%evaluated)e%drag_changed=.true.
        end associate
    end subroutine

    subroutine refresh(s)
        type(studio_t),intent(inout) :: s
        type(debug) :: issue
        character(:),allocatable :: error
        associate(e=>s%deformation)
            e%revision=e%revision+1
            call preview_deformation_edit(e%draft,error,issue)
            e%evaluated=len(error)==0
            e%ready=e%evaluated
            call show_studio_diagnostic(s,issue,5000,'deform')
            call s%surface%update()
        end associate
    end subroutine

    recursive subroutine edit_number(data)
        class(*),optional,intent(inout) :: data
        type(frame_t) :: frame
        real(rk) :: xyz(3),delta(3),weight,values(4)
        integer :: i
        logical :: changed_weight
        select type(s=>data)
        type is(studio_t)
            associate(e=>s%deformation)
                if(e%sync.or..not.allocated(e%draft))return
                if(e%page%currentIndex()==linked_lattice_page)return
                do i=1,4
                    if(.not.parse_parameter_number(e%decimal,e%field(i)%text(),values(i)))then
                        e%ready=.false.
                        return
                    end if
                end do
                weight=values(4)
                frame=handle_frame(e)
                xyz=e%draft%lattice%handle_position(e%active,frame)
                delta=0.0_rk
                do i=1,3
                    if(values(i)==e%displayed(i))cycle
                    delta(i)=model_length(values(i),s%document%model_unit,e%unit)-xyz(i)
                end do
                changed_weight=weight/=e%displayed(4)
                if(.not.changed_weight.and.all(delta==0.0_rk))then
                    call clear_studio_diagnostic(s,'deform')
                    e%ready=.true.
                    return
                end if
                if(changed_weight)then
                    call change_handles(s,delta,frame,weight)
                else
                    call change_handles(s,delta,frame)
                end if
                if(e%ready)e%displayed=values
            end associate
        end select
    end subroutine

    subroutine paint_lattice(p,s)
        type(QPainter),intent(inout) :: p
        type(studio_t),intent(in) :: s
        type(camera_t) :: camera
        real(rk),allocatable :: xy(:,:)
        real(rk) :: q(3)
        integer :: i
        if(.not.prepare_camera(s,camera))return
        call p%save()
        associate(e=>s%deformation)
            xy=reshape([(camera%project(e%handles(i,:)),i=1,size(e%handles,1))],[3,size(e%handles,1)])
            call p%setPen(QPen(QColor(192,148,72),1.0_rk))
            call paint_tensor_lines(p,xy,e%draft%lattice%volume%control_count(),[.true.,.true.,.true.],huge(1),.false.,camera=camera)
            call p%setBrush(QColor(244,181,75))
            do i=1,size(e%handles,1)
                if(camera%is_visible(xy(3,i)))call draw_dot(p,xy(:2,i),2.8_rk)
            end do
            call p%setBrush(QColor(255,244,197))
            if(camera%is_visible(xy(3,e%active)))call draw_dot(p,xy(:2,e%active),5.0_rk)
            if(e%drag_constraint%currentIndex()>0.and..not.e%pin%isChecked())then
                call paint_frame_axes(p,camera,handle_frame(e),e%handles(e%active,:),e%drag_constraint%currentIndex())
            end if
            if(e%pin%isChecked().or.any(e%draft%pinned))then
                do i=1,size(e%draft%mapped,1)
                    if(.not.e%draft%movable(i))cycle
                    if(.not.e%pin%isChecked().and..not.e%draft%pinned(i))cycle
                    q=camera%project(e%draft%mapped(i,:))
                    if(.not.camera%is_visible(q(3)))cycle
                    call p%setBrush(QColor(70,174,205))
                    if(e%draft%pinned(i))call p%setBrush(QColor(244,99,104))
                    call draw_dot(p,q(:2),4.0_rk)
                end do
            end if
        end associate
        call p%restore()
    end subroutine

    subroutine pin_mode(checked,data)
        logical,intent(in) :: checked
        class(*),optional,intent(inout) :: data
        select type(s=>data)
        type is(studio_t)
            associate(e=>s%deformation)
            if(checked)call s%status%showMessage('Click a geometry control to pin or release it. Pinned controls are red.')
            call s%surface%QtfWidget%update()
            end associate
        end select
    end subroutine

    subroutine press_lattice(s,x,y)
        type(studio_t),intent(inout) :: s
        real(rk),intent(in) :: x,y
        type(camera_t) :: camera
        real(rk) :: q(3),dist,best,depth
        integer :: i,hit,n
        logical :: pin,state
        if(.not.prepare_camera(s,camera))return
        associate(e=>s%deformation)
            e%last=[x,y]
            e%drag=.false.
            pin=e%pin%isChecked()
            n=merge(size(e%draft%mapped,1),size(e%handles,1),pin)
            hit=0
            best=10.0_rk
            depth=-huge(depth)
            do i=1,n
                if(pin)then
                    if(.not.e%draft%movable(i))cycle
                    q=camera%project(e%draft%mapped(i,:))
                else
                    q=camera%project(e%handles(i,:))
                end if
                if(.not.camera%is_visible(q(3)))cycle
                dist=norm2(q(:2)-e%last)
                if(dist>best)cycle
                if(abs(dist-best)<1.0e-6_rk.and.q(3)<depth)cycle
                best=dist
                hit=i
                depth=q(3)
            end do
            if(hit==0)return
            if(pin)then
                state=.not.e%draft%pinned(hit)
                call pin_geometry_control(e%draft,hit,state)
                call refresh(s)
            else if(e%page%currentIndex()==linked_lattice_page)then
                call e%index%setValue(hit)
            else
                e%drag_start=e%draft%lattice%volume
                e%drag=.true.
                e%drag_changed=.false.
                e%active=hit
                call sync_fields(s)
                call s%surface%QtfWidget%update()
            end if
        end associate
    end subroutine

    subroutine drag_lattice(s,x,y)
        type(studio_t),intent(inout) :: s
        real(rk),intent(in) :: x,y
        type(camera_t) :: c
        type(frame_t) :: frame
        real(rk) :: pos(2),d(2),delta(3)
        if(.not.prepare_camera(s,c))return
        pos=[x,y]
        d=pos-s%deformation%last
        if(all(d==0.0_rk))return
        s%deformation%last=pos
        frame=handle_frame(s%deformation)
        if(.not.screen_drag_offset(c,frame,d,s%deformation%drag_constraint%currentIndex(),delta, &
            s%deformation%handles(s%deformation%active,:)))then
            call s%status%showMessage('This axis points along the view. Orbit to drag it, or enter its coordinate.',4500)
            s%deformation%drag=.false.
            return
        end if
        if(all(delta==0.0_rk))return
        call change_handles(s,delta,frame)
        call sync_fields(s)
    end subroutine

    subroutine finish_lattice_drag(s,x,y)
        type(studio_t),intent(inout) :: s
        real(rk),intent(in) :: x,y
        if(.not.s%deformation%drag)return
        call drag_lattice(s,x,y)
        s%deformation%drag=.false.
        if(s%deformation%drag_changed.and.s%deformation%evaluated)call keep_editing(s)
        if(allocated(s%deformation%drag_start))deallocate(s%deformation%drag_start)
    end subroutine

    subroutine keep_editing(data)
        class(*),optional,intent(inout) :: data
        select type(s=>data)
        type is(studio_t)
            if(.not.allocated(s%deformation%draft).or..not.s%deformation%ready)return
            call s%deformation%commit(s%callback)
        end select
    end subroutine

    subroutine cancel_lattice_drag(s)
        type(studio_t),intent(inout) :: s
        associate(e=>s%deformation)
            e%drag=.false.
            e%drag_changed=.false.
            if(.not.allocated(e%drag_start))return
            e%draft%lattice%volume=e%drag_start
            deallocate(e%drag_start)
            call load_handles(s)
            call refresh(s)
        end associate
    end subroutine

    subroutine exit_lattice(data)
        class(*),optional,intent(inout) :: data
        select type(s=>data)
        type is(studio_t)
            call close_deformation_controls(s)
            call s%status%showMessage('Exited deformation',2500)
        end select
    end subroutine
end module forcad_studio_viewport_deform
