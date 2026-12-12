module studio_viewport_deformation
    use studio_signals, only: connect_notification
    use qt, only: QWidget,QVBoxLayout,QHBoxLayout,QGridLayout,QRegularExpressionValidator,QSpinBox,QLineEdit,QComboBox, &
        QLabel,QPushButton,QCheckBox,Qt_PlainText,Qt_AlignRight,Qt_AlignBottom,QTimer_singleShot,QSizePolicy_Ignored,QSizePolicy_Fixed, &
        QPainter,QColor,QPen
    use forcad, only: rk,coordinate_frame
    use studio_deformation_edit, only: preview_deformation_edit,edit_lattice_structure,pin_geometry_control
    use studio_state, only: studio_t,viewport_deformation_editor
    use studio_theme, only: build_opaque_panel,studio_viewport_controls_fill,studio_style_primary
    use studio_parameter_editor, only: parameter_number_pattern,parse_parameter_number
    use studio_units, only: display_length,model_length,length_caption
    use studio_presentation_text, only: integer_text,number_text
    use studio_viewport_camera, only: viewport_camera,prepare_camera,project_vertex,fit_viewport_bounds
    use studio_viewport_primitives, only: paint_tensor_lines,draw_dot
    use studio_viewport_transform, only: screen_drag_offset,paint_frame_axes
    implicit none(type,external)
    private
    public :: build_deformation_controls,open_deformation_controls,close_deformation_controls,paint_lattice,press_lattice,drag_lattice

    public :: finish_lattice_drag,sync_lattice_preview,cancel_lattice_drag

    abstract interface
        subroutine canvas_layout_handler(s)
            import studio_t
            implicit none(type,external)
            type(studio_t),intent(inout),target :: s
        end subroutine
    end interface
    procedure(canvas_layout_handler),pointer :: switch_canvas=>null()

contains

    subroutine build_deformation_controls(s,layout,apply,change_layout)
        type(studio_t),intent(inout),target :: s
        type(QVBoxLayout),intent(in) :: layout
        procedure(canvas_layout_handler) :: change_layout
        interface
            subroutine apply(data)
                implicit none(type,external)
                class(*),optional,intent(inout) :: data
            end subroutine
        end interface
        type(QWidget) :: frame,page
        type(QVBoxLayout) :: body
        type(QHBoxLayout) :: header,actions,coordinate_line,drag_line
        type(QGridLayout) :: grid
        type(QPushButton) :: button
        integer :: i
        character(*),parameter :: xyz='XYZ',uvw='UVW'
        s%callback%workspace=>s
        switch_canvas=>change_layout
        associate(e=>s%deformation)
            call build_opaque_panel(e%panel,frame,studio_viewport_controls_fill,'studioViewportControlsFrame',s%viewport_aperture)
            call e%panel%setObjectName('studioDeformationControls')
            call e%panel%setFixedWidth(300)
            call e%panel%setSizePolicy(QSizePolicy_Fixed,QSizePolicy_Fixed)
            body=QVBoxLayout(frame)
            call body%setContentsMargins(7,6,7,6)
            call body%setSpacing(4)
            header=QHBoxLayout()
            e%title=QLabel('Control lattice')
            call e%title%setTextFormat(Qt_PlainText)
            call e%title%setSizePolicy(QSizePolicy_Ignored,QSizePolicy_Fixed)
            call header%addWidget(e%title,1)
            e%page=QComboBox()
            call e%page%setObjectName('studioDeformationPage')
            call e%page%setAccessibleName('Control lattice properties')
            call e%page%addItem('Handles')
            call e%page%addItem('Knots and degree')
            call e%page%addItem('Parameter domain')
            call header%addWidget(e%page)
            call body%addLayout(header)
            e%decimal=QRegularExpressionValidator(parameter_number_pattern,frame)
            e%axis=QComboBox()
            call e%axis%setAccessibleName('Lattice parameter direction')
            call e%axis%setObjectName('studioLatticeAxis')
            do i=1,3
                call e%axis%addItem(uvw(i:i)//' direction')
            end do
            call body%addWidget(e%axis)
            page=QWidget()
            grid=QGridLayout(page)
            call grid%setContentsMargins(0,0,0,0)
            call grid%setSpacing(4)
            coordinate_line=QHBoxLayout()
            e%coordinate_caption=QLabel('Coordinates')
            call coordinate_line%addWidget(e%coordinate_caption)
            e%coordinates=QComboBox()
            call e%coordinates%setObjectName('studioLatticeCoordinates')
            call e%coordinates%setAccessibleName('Handle coordinates')
            call e%coordinates%setSizePolicy(QSizePolicy_Ignored,QSizePolicy_Fixed)
            call coordinate_line%addWidget(e%coordinates,1)
            call grid%addLayout(coordinate_line,0,0,1,2)
            e%index=QSpinBox()
            call e%index%setObjectName('studioLatticeHandle')
            call e%index%setPrefix('Handle ')
            call e%index%setAccessibleName('Lattice handle')
            call grid%addWidget(e%index,1,0)
            e%mode=QComboBox()
            call e%mode%setAccessibleName('Handles to move')
            call e%mode%addItem('One handle')
            do i=1,3
                call e%mode%addItem(uvw(i:i)//' row')
            end do
            call grid%addWidget(e%mode,1,1)
            do i=1,4
                if(i<=3)then
                    call numeric_field(e%field(i),xyz(i:i),grid,2+(i-1)/2,mod(i-1,2))
                else
                    call numeric_field(e%field(i),'Weight',grid,2+(i-1)/2,mod(i-1,2))
                end if
                call e%field(i)%setObjectName('studioLatticeField'//integer_text(i))
                call connect_notification(e%field(i)%textChanged,edit_number,s)
                call e%field(i)%returnPressed%connect(keep_editing,s)
            end do
            e%drag_constraint=QComboBox()
            call e%drag_constraint%setObjectName('studioLatticeDragConstraint')
            call e%drag_constraint%setAccessibleName('Drag along a coordinate axis')
            call e%drag_constraint%addItem('Free drag')
            do i=1,3
                call e%drag_constraint%addItem('Drag along '//xyz(i:i))
            end do
            drag_line=QHBoxLayout()
            call drag_line%setSpacing(4)
            call e%drag_constraint%setSizePolicy(QSizePolicy_Ignored,QSizePolicy_Fixed)
            call drag_line%addWidget(e%drag_constraint,1)
            e%pin=QCheckBox('Pin controls')
            call e%pin%setAccessibleName('Pin geometry controls')
            call e%pin%setToolTip('Pick a geometry control point to pin or release it.')
            call drag_line%addWidget(e%pin)
            call grid%addLayout(drag_line,4,0,1,2)
            e%sections(1)=page
            call body%addWidget(page)

            page=QWidget()
            grid=QGridLayout(page)
            call grid%setContentsMargins(0,0,0,0)
            call grid%setSpacing(4)
            e%degree=QLabel('')
            call e%degree%setObjectName('studioLatticeDegree')
            call grid%addWidget(e%degree,0,0,1,2)
            button=QPushButton('Reduce degree')
            call button%clicked%connect(reduce,s)
            call grid%addWidget(button,1,0)
            button=QPushButton('Elevate degree')
            call button%clicked%connect(elevate,s)
            call grid%addWidget(button,1,1)
            e%knots=QComboBox()
            call e%knots%setAccessibleName('Stored knots and multiplicities')
            call grid%addWidget(e%knots,2,0)
            call numeric_field(e%knot,'Knot',grid,2,1)
            button=QPushButton('Remove knot')
            call button%clicked%connect(remove_knot,s)
            call grid%addWidget(button,3,0)
            button=QPushButton('Insert knot')
            call button%clicked%connect(insert_knot,s)
            call grid%addWidget(button,3,1)
            button=QPushButton('Move stored knot')
            call button%clicked%connect(move_knot,s)
            call grid%addWidget(button,4,0)
            call numeric_field(e%tolerance,'Tol.',grid,4,1)
            e%sections(2)=page
            call body%addWidget(page)

            page=QWidget()
            grid=QGridLayout(page)
            call grid%setContentsMargins(0,0,0,0)
            call grid%setSpacing(4)
            call numeric_field(e%bounds(1),'From',grid,0,0)
            call numeric_field(e%bounds(2),'To',grid,0,1)
            button=QPushButton('Set domain')
            call button%clicked%connect(set_domain,s)
            call grid%addWidget(button,1,0,1,2)
            e%sections(3)=page
            call body%addWidget(page)

            actions=QHBoxLayout()
            button=QPushButton('Cancel')
            call button%clicked%connect(cancel,s)
            e%apply=QPushButton('Done')
            call e%apply%setObjectName('studioApplyDeformation')
            call studio_style_primary(e%apply)
            call e%apply%clicked%connect(apply,s%callback)
            call actions%addWidget(button)
            call actions%addWidget(e%apply)
            call body%addLayout(actions)
            call e%pin%toggled%connect(pin_mode,s)
            call e%index%valueChanged%connect(select_handle,s)
            call e%axis%currentIndexChanged%connect(axis_changed,s)
            call e%coordinates%currentIndexChanged%connect(coordinates_changed,s)
            call e%drag_constraint%currentIndexChanged%connect(constraint_changed,s)
            call e%knots%currentIndexChanged%connect(pick_knot,s)
            call e%page%currentIndexChanged%connect(page_changed,s)
            call layout%addWidget(e%panel,alignment=ior(Qt_AlignRight,Qt_AlignBottom))
            call e%panel%hide()
        end associate
    end subroutine

    subroutine numeric_field(field,label,grid,row,column)
        type(QLineEdit),intent(out) :: field
        character(*),intent(in) :: label
        type(QGridLayout),intent(in) :: grid
        integer,intent(in) :: row,column
        type(QHBoxLayout) :: line
        type(QLabel) :: caption
        type(QWidget) :: cell
        cell=QWidget()
        line=QHBoxLayout(cell)
        call line%setContentsMargins(0,0,0,0)
        call line%setSpacing(4)
        caption=QLabel(label)
        call line%addWidget(caption)
        field=QLineEdit()
        call field%setAccessibleName(label)
        call field%setSizePolicy(QSizePolicy_Ignored,QSizePolicy_Fixed)
        call line%addWidget(field,1)
        call grid%addWidget(cell,row,column)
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
            call e%sections(2)%hide()
            call e%sections(3)%hide()
            call e%axis%setCurrentIndex(0)
            call e%axis%hide()
            call e%mode%setCurrentIndex(0)
            call e%coordinate_caption%setText(length_caption('Coordinates',unit))
            call e%coordinates%clear()
            call e%coordinates%addItem(e%draft%frame_name)
            if(e%draft%frame_name/='World')call e%coordinates%addItem('World')
            call e%coordinates%setCurrentIndex(0)
            call e%coordinates%setToolTip(e%draft%frame_name)
            call e%drag_constraint%setCurrentIndex(0)
            call e%pin%setChecked(.false.)
            call e%tolerance%setText(number_text(display_length(1.0e-10_rk,s%document%model_unit,unit)))
            call e%tolerance%setAccessibleName(length_caption('Removal and reduction tolerance',unit))
            call e%apply%setEnabled(.true.)
            call load_handles(s)
            call sync_structure(s,.true.)
            e%restore_canvas=.not.s%canvas_only.and.s%viewport_aperture%width()<2*e%panel%width()
            if(e%restore_canvas)then
                e%previous_camera_frame=s%camera_frame
                e%previous_view=[s%yaw,s%pitch,s%zoom,s%pan_x,s%pan_y]
                call switch_canvas(s)
            end if
            call e%panel%show()
            call QTimer_singleShot(0,frame_lattice,s)
            call s%surface%setFocus()
            call s%surface%QtfWidget%update()
            call s%status%showMessage('Deform · '//name//' · Drag a gold handle or choose a property.',4500)
        end associate
    end subroutine

    subroutine frame_lattice(data)
        class(*),optional,intent(inout) :: data
        select type(s=>data)
        type is(studio_t)
            if(.not.allocated(s%deformation%draft))return
            call fit_viewport_bounds(s,minval(s%deformation%handles,dim=1),maxval(s%deformation%handles,dim=1),.true.)
            call s%surface%update()
        end select
    end subroutine

    subroutine close_deformation_controls(s)
        type(studio_t),intent(inout) :: s
        associate(e=>s%deformation)
            if(.not.allocated(e%draft))return
            e%sync=.true.
            e%drag=.false.
            e%revision=e%revision+1
            if(allocated(e%drag_start))deallocate(e%drag_start)
            e%continuing=.false.
            deallocate(e%draft,e%target)
            if(allocated(e%handles))deallocate(e%handles,e%weights)
            if(allocated(e%knot_values))deallocate(e%knot_values)
            call e%panel%hide()
            if(e%restore_canvas.and.s%canvas_only)then
                e%restore_canvas=.false.
                call switch_canvas(s%callback%workspace)
                s%camera_frame=e%previous_camera_frame
                s%yaw=e%previous_view(1)
                s%pitch=e%previous_view(2)
                s%zoom=e%previous_view(3)
                s%pan_x=e%previous_view(4)
                s%pan_y=e%previous_view(5)
            end if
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
            e%handles=e%draft%lattice%volume%get_Xc()
            call load_weights(e)
            e%active=min(e%active,size(e%handles,1))
            call e%index%setRange(1,size(e%handles,1))
            call sync_fields(s)
        end associate
    end subroutine

    subroutine load_weights(e)
        type(viewport_deformation_editor),intent(inout) :: e
        e%weights=e%draft%lattice%volume%get_Wc()
        if(size(e%weights)==0)then
            deallocate(e%weights)
            allocate(e%weights(size(e%handles,1)),source=1.0_rk)
        end if
    end subroutine

    function handle_frame(e) result(frame)
        type(viewport_deformation_editor),intent(in) :: e
        type(coordinate_frame) :: frame
        if(e%coordinates%currentIndex()==0)frame=e%draft%lattice%get_frame()
    end function

    subroutine coordinates_changed(i,data)
        integer,intent(in) :: i
        class(*),optional,intent(inout) :: data
        select type(s=>data)
        type is(studio_t)
            associate(e=>s%deformation)
                if(e%sync.or.i<0.or..not.allocated(e%draft))return
                e%drag=.false.
                call e%coordinates%setToolTip(e%coordinates%currentText())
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
            knots=e%draft%lattice%volume%get_knot(axis)
            degree=e%draft%lattice%volume%get_degree(axis)
            call e%degree%setText('Degree '//integer_text(degree)//'  ·  '// &
                integer_text(e%draft%lattice%volume%get_nc(axis))//' handles on axis')
            call e%bounds(1)%setText(number_text(knots(1)))
            call e%bounds(2)%setText(number_text(knots(size(knots))))
            if(.not.parse_parameter_number(e%decimal,e%knot%text(),current).or.reset_value)then
                current=knots(1)*0.5_rk+knots(size(knots))*0.5_rk
                call e%knot%setText(number_text(current))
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

    subroutine page_changed(i,data)
        integer,intent(in) :: i
        class(*),optional,intent(inout) :: data
        select type(s=>data)
        type is(studio_t)
            if(s%deformation%sync.or..not.allocated(s%deformation%draft))return
            call s%deformation%sections(1)%setVisible(i==0)
            call s%deformation%sections(2)%setVisible(i==1)
            call s%deformation%sections(3)%setVisible(i==2)
            call s%deformation%axis%setVisible(i/=0)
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
        end select
    end subroutine

    subroutine change_structure(data,operation)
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
                call edit_lattice_structure(e%draft,operation,e%axis%currentIndex()+1,error,value,tol,upper)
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
            xyz=e%draft%lattice%handle_position(e%active,handle_frame(e))
            do d=1,3
                e%displayed(d)=display_length(xyz(d),s%document%model_unit,e%unit)
                call e%field(d)%setText(number_text(e%displayed(d)))
                call e%field(d)%setProperty('cursorPosition',0)
            end do
            e%displayed(4)=e%weights(e%active)
            call e%field(4)%setText(number_text(e%displayed(4)))
            call e%field(4)%setProperty('cursorPosition',0)
            call e%apply%setEnabled(.true.)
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
        type(coordinate_frame),intent(in) :: frame
        real(rk),intent(in) :: delta(3)
        real(rk),optional,intent(in) :: weight
        character(:),allocatable :: error
        associate(e=>s%deformation)
            call e%draft%lattice%edit_handle(e%active,error,row=e%mode%currentIndex(),offset=delta,weight=weight,frame=frame)
            if(len(error)>0)then
                call e%apply%setEnabled(.false.)
                call s%status%showMessage(error,5000,warning=.true.)
                return
            end if
            if(any(delta/=0.0_rk))then
                if(e%mode%currentIndex()==0)then
                    e%handles(e%active,:)=e%draft%lattice%handle_position(e%active)
                else
                    e%handles=e%draft%lattice%volume%get_Xc()
                end if
            end if
            if(present(weight))call load_weights(e)
            call refresh(s)
            if(e%drag.and.e%evaluated)e%drag_changed=.true.
        end associate
    end subroutine

    subroutine refresh(s)
        type(studio_t),intent(inout) :: s
        character(:),allocatable :: error
        associate(e=>s%deformation)
            e%revision=e%revision+1
            call preview_deformation_edit(e%draft,error)
            e%evaluated=len(error)==0
            call e%apply%setEnabled(e%evaluated)
            if(len(error)>0)call s%status%showMessage(error,5000,warning=.true.)
            call s%surface%update()
        end associate
    end subroutine

    recursive subroutine edit_number(data)
        class(*),optional,intent(inout) :: data
        type(coordinate_frame) :: frame
        real(rk) :: xyz(3),delta(3),weight,values(4)
        integer :: i
        logical :: changed_weight
        select type(s=>data)
        type is(studio_t)
            associate(e=>s%deformation)
                if(e%sync.or..not.allocated(e%draft))return
                do i=1,4
                    if(.not.parse_parameter_number(e%decimal,e%field(i)%text(),values(i)))then
                        call e%apply%setEnabled(.false.)
                        return
                    end if
                end do
                weight=values(4)
                if(weight<=0.0_rk)then
                    call s%status%showMessage('Enter a positive lattice weight.')
                    call e%apply%setEnabled(.false.)
                    return
                end if
                frame=handle_frame(e)
                xyz=e%draft%lattice%handle_position(e%active,frame)
                delta=0.0_rk
                do i=1,3
                    if(values(i)==e%displayed(i))cycle
                    delta(i)=model_length(values(i),s%document%model_unit,e%unit)-xyz(i)
                end do
                changed_weight=weight/=e%displayed(4)
                if(.not.changed_weight.and.all(delta==0.0_rk))then
                    call e%apply%setEnabled(.true.)
                    return
                end if
                if(changed_weight)then
                    call change_handles(s,delta,frame,weight)
                else
                    call change_handles(s,delta,frame)
                end if
                if(e%apply%isEnabled())e%displayed=values
            end associate
        end select
    end subroutine

    subroutine paint_lattice(p,s)
        type(QPainter),intent(inout) :: p
        type(studio_t),intent(in) :: s
        type(viewport_camera) :: camera
        real(rk),allocatable :: xy(:,:)
        real(rk) :: q(3)
        integer :: i
        if(.not.prepare_camera(s,camera))return
        call p%save()
        associate(e=>s%deformation)
            xy=reshape([(project_vertex(camera,e%handles(i,:)),i=1,size(e%handles,1))],[3,size(e%handles,1)])
            call p%setPen(QPen(QColor(192,148,72),1.0_rk))
            call paint_tensor_lines(p,xy,e%draft%lattice%volume%get_nc(),[.true.,.true.,.true.],huge(1),.false.)
            call p%setBrush(QColor(244,181,75))
            do i=1,size(e%handles,1)
                call draw_dot(p,xy(:2,i),2.8_rk)
            end do
            call p%setBrush(QColor(255,244,197))
            call draw_dot(p,xy(:2,e%active),5.0_rk)
            if(e%drag_constraint%currentIndex()>0.and..not.e%pin%isChecked())then
                call paint_frame_axes(p,camera,handle_frame(e),e%handles(e%active,:),e%drag_constraint%currentIndex())
            end if
            if(e%pin%isChecked().or.any(e%draft%pinned))then
                do i=1,size(e%draft%mapped,1)
                    if(.not.e%draft%movable(i))cycle
                    if(.not.e%pin%isChecked().and..not.e%draft%pinned(i))cycle
                    q=project_vertex(camera,e%draft%mapped(i,:))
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
        type(viewport_camera) :: camera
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
                    q=project_vertex(camera,e%draft%mapped(i,:))
                else
                    q=project_vertex(camera,e%handles(i,:))
                end if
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
        type(viewport_camera) :: c
        type(coordinate_frame) :: frame
        real(rk) :: pos(2),d(2),delta(3)
        if(.not.prepare_camera(s,c))return
        pos=[x,y]
        d=pos-s%deformation%last
        if(all(d==0.0_rk))return
        s%deformation%last=pos
        frame=handle_frame(s%deformation)
        if(.not.screen_drag_offset(c,frame,d,s%deformation%drag_constraint%currentIndex(),delta))then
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
            s%deformation%continuing=.true.
            call s%deformation%apply%click()
            s%deformation%continuing=.false.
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

    subroutine cancel(data)
        class(*),optional,intent(inout) :: data
        select type(s=>data)
        type is(studio_t)
            call close_deformation_controls(s)
            call s%status%showMessage('Free-form deformation cancelled',2500)
        end select
    end subroutine
end module studio_viewport_deformation
