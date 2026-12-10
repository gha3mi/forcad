module studio_viewport_deformation
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
    use studio_signals, only: connect_notification
    use qt, only: QWidget,QVBoxLayout,QHBoxLayout,QGridLayout,QRegularExpressionValidator,QSpinBox,QLineEdit,QComboBox, &
        QLabel,QPushButton,QCheckBox,QMouseEvent,Qt_PlainText,Qt_AlignRight,Qt_AlignBottom,QTimer_singleShot,QSizePolicy_Ignored,QSizePolicy_Fixed, &
        QPainter,QColor,QPen
    use forcad, only: rk
    use studio_deformation_edit, only: deformation_edit,preview_deformation_edit,edit_lattice_structure, &
        change_lattice_handles,pin_geometry_control,set_deformation_boundary_pin,preview_validated_deformation, &
        prepare_surface_grab,surface_pull_frame
    use studio_selection, only: selection_patch,pick_face
    use studio_state, only: studio_t
    use studio_theme, only: build_opaque_panel,studio_viewport_controls_fill,studio_style_primary
    use studio_parameter_editor, only: parameter_number_pattern,parse_parameter_number
    use studio_units, only: display_length,model_length,length_caption
    use studio_presentation_text, only: integer_text,number_text
    use studio_viewport_camera, only: viewport_camera,prepare_camera,project_vertex,fit_viewport_bounds
    use studio_viewport_primitives, only: paint_tensor_lines,draw_dot
    use studio_viewport_scene, only: pick_deformation_surface
    implicit none(type,external)
    private
    public :: build_deformation_controls,open_deformation_controls,close_deformation_controls,paint_lattice,press_lattice,drag_lattice

    public :: sync_lattice_preview,finish_lattice_drag,arm_surface_pull_handle,live_grab_commit_handler

    integer,parameter :: pull_view=1,pull_face_normal=2,pull_custom=6
    character(6),parameter :: pull_labels(6)=[character(6) :: 'View','Normal','X','Y','Z','Vector']

    abstract interface
        subroutine live_grab_commit_handler(s,error)
            import studio_t
            implicit none(type,external)
            type(studio_t),intent(inout),target :: s
            character(:),allocatable,intent(out) :: error
        end subroutine live_grab_commit_handler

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
        type(QWidget) :: frame,page,pull_frame
        type(QVBoxLayout) :: body,pull_body
        type(QHBoxLayout) :: header,actions,pull_row
        type(QGridLayout) :: grid
        type(QPushButton) :: button
        integer :: i
        character(*),parameter :: xyz='XYZ',uvw='UVW'
        s%callback%workspace=>s
        switch_canvas=>change_layout
        associate(e=>s%deformation)
            call build_opaque_panel(e%panel,frame,studio_viewport_controls_fill,'studioViewportControlsFrame',s%viewport_aperture)
            call e%panel%setObjectName('studioDeformationControls')
            call e%panel%setFixedWidth(282)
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
            e%index=QSpinBox()
            call e%index%setObjectName('studioLatticeHandle')
            call e%index%setPrefix('Handle ')
            call e%index%setAccessibleName('Lattice handle')
            call grid%addWidget(e%index,0,0)
            e%mode=QComboBox()
            call e%mode%setAccessibleName('Handles to move')
            call e%mode%addItem('One handle')
            do i=1,3
                call e%mode%addItem(uvw(i:i)//' row')
            end do
            call grid%addWidget(e%mode,0,1)
            do i=1,4
                if(i<=3)then
                    call numeric_field(e%field(i),xyz(i:i),grid,1+(i-1)/2,mod(i-1,2))
                else
                    call numeric_field(e%field(i),'Weight',grid,1+(i-1)/2,mod(i-1,2))
                end if
                call e%field(i)%setObjectName('studioLatticeField'//integer_text(i))
                call connect_notification(e%field(i)%textChanged,edit_number,s)
            end do
            e%pin=QCheckBox('Pin geometry controls')
            call grid%addWidget(e%pin,3,0,1,2)
            e%pin_boundary=QPushButton('Pin selected face')
            call e%pin_boundary%setObjectName('studioPinDeformationFace')
            call e%pin_boundary%setToolTip('Keep this face and its shared control points fixed during this edit.')
            call e%pin_boundary%clicked%connect(toggle_boundary_pin,s)
            call grid%addWidget(e%pin_boundary,4,0,1,2)
            call e%pin_boundary%hide()
            e%grab_mode=QComboBox()
            call e%grab_mode%setObjectName('studioDeformationGrabMode')
            call e%grab_mode%setAccessibleName('Deformation drag mode')
            call e%grab_mode%addItem('Lattice handles')
            call e%grab_mode%addItem('Grab surface · Local')
            call e%grab_mode%addItem('Grab surface · Wide')
            call e%grab_mode%currentIndexChanged%connect(grab_mode_changed,s)
            call grid%addWidget(e%grab_mode,5,0,1,2)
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
            e%apply=QPushButton('Apply')
            call e%apply%setObjectName('studioApplyDeformation')
            call studio_style_primary(e%apply)
            call e%apply%clicked%connect(apply,s%callback)
            call actions%addWidget(button)
            call actions%addWidget(e%apply)
            call body%addLayout(actions)
            call e%pin%toggled%connect(pin_mode,s)
            call e%index%valueChanged%connect(select_handle,s)
            call e%axis%currentIndexChanged%connect(axis_changed,s)
            call e%knots%currentIndexChanged%connect(pick_knot,s)
            call e%page%currentIndexChanged%connect(page_changed,s)
            call layout%addWidget(e%panel,alignment=ior(Qt_AlignRight,Qt_AlignBottom))
            call e%panel%hide()

            call build_opaque_panel(e%pull_options,pull_frame,studio_viewport_controls_fill, &
                'studioPullOptions',s%viewport_aperture)
            pull_body=QVBoxLayout(pull_frame)
            call pull_body%setContentsMargins(6,5,6,5)
            pull_row=QHBoxLayout()
            e%pull_radius=QLineEdit('',e%pull_options)
            call e%pull_radius%setPlaceholderText('Radius')
            call e%pull_radius%setMaximumWidth(89)
            call e%pull_radius%setAccessibleName('Pull influence radius in display units')
            call pull_row%addWidget(e%pull_radius)
            button=QPushButton('Fit radius',e%pull_options)
            call button%setToolTip('Set the influence radius to the size of the deformation cage.')
            call button%clicked%connect(fit_pull_radius,s)
            call pull_row%addWidget(button)
            call pull_body%addLayout(pull_row)
            pull_row=QHBoxLayout()
            do i=1,3
                e%pull_vector(i)=QLineEdit('',e%pull_options)
                call e%pull_vector(i)%setPlaceholderText(xyz(i:i))
                call e%pull_vector(i)%setAccessibleName('Custom pull direction '//xyz(i:i))
                call e%pull_vector(i)%setMaximumWidth(48)
                call pull_row%addWidget(e%pull_vector(i))
            end do
            call pull_body%addLayout(pull_row)
            call layout%addWidget(e%pull_options,alignment=ior(Qt_AlignRight,Qt_AlignBottom))
            call e%pull_options%hide()
        end associate
    end subroutine

    subroutine fit_pull_radius(data)
        class(*),optional,intent(inout) :: data
        real(rk) :: extent

        select type(s=>data)
        type is(studio_t)
            associate(e=>s%deformation)
                if(e%pull_member==0.or.e%drag)return
                if(.not.allocated(e%handles))return
                extent=norm2(maxval(e%handles,dim=1)-minval(e%handles,dim=1))
                if(extent<=0.0_rk.or..not.ieee_is_finite(extent))return
                call e%pull_radius%setText(number_text(display_length(extent,s%document%model_unit,e%unit)))
                call s%surface%setFocus()
            end associate
        end select
    end subroutine fit_pull_radius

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

    subroutine arm_surface_pull_handle(s,id,side,error)
        type(studio_t),intent(inout) :: s
        integer,intent(in) :: id,side
        character(:),allocatable,intent(out) :: error
        integer :: member,i

        error='Choose an editable, unpinned surface or volume face.'
        if(.not.allocated(s%deformation%draft))return
        associate(e=>s%deformation)
            member=findloc(e%draft%ids,id,dim=1)
            if(member==0.or.side<1.or.side>merge(6,1,e%draft%kind==3).or.e%draft%kind<2)return
            if(allocated(e%draft%boundary_pins))then
                if(e%draft%boundary_pins(side,member))return
            end if
            e%pull_member=member
            e%pull_side=side
            e%pull_mode=0
            e%pull_anchor_set=.false.
            e%grab_delta=0.0_rk
            call e%pull_radius%setText('')
            do i=1,3
                call e%pull_vector(i)%setText('')
            end do
            call e%panel%hide()
            call e%pull_options%show()
            call s%surface%setFocus()
        end associate
        error=''
        call s%surface%QtfWidget%update()
    end subroutine arm_surface_pull_handle

    pure function pull_badge(anchor,mode) result(center)
        real(rk),intent(in) :: anchor(2)
        integer,intent(in) :: mode
        real(rk) :: center(2),angle

        angle=acos(-1.0_rk)*real(mode-1,rk)/3.0_rk
        center=anchor+64.0_rk*[sin(angle),-cos(angle)]
    end function pull_badge

    subroutine pull_screen_axis(camera,point,direction,axis,pixels)
        type(viewport_camera),intent(in) :: camera
        real(rk),intent(in) :: point(3),direction(3)
        real(rk),intent(out) :: axis(2),pixels
        real(rk) :: origin(3),tip(3),projection

        origin=project_vertex(camera,point)
        tip=project_vertex(camera,point+direction/camera%scale)
        axis=tip(:2)-origin(:2)
        projection=norm2(axis)
        pixels=projection*camera%scale
        if(projection<0.24_rk)then
            axis=[0.0_rk,-1.0_rk]
            pixels=camera%scale
        else
            axis=axis/projection
        end if
    end subroutine pull_screen_axis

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
            call e%panel%setAccessibleName('Control lattice for '//name)
            call e%page%setCurrentIndex(0)
            call e%sections(1)%show()
            call e%sections(2)%hide()
            call e%sections(3)%hide()
            call e%axis%setCurrentIndex(0)
            call e%axis%hide()
            call e%mode%setCurrentIndex(0)
            call e%pin%setChecked(.false.)
            call e%grab_mode%setCurrentIndex(0)
            call e%grab_mode%setVisible(e%draft%kind>1)
            call sync_boundary_button(s)
            call e%tolerance%setText(number_text(display_length(1.0e-10_rk,s%document%model_unit,unit)))
            call e%tolerance%setAccessibleName(length_caption('Removal and reduction tolerance',unit))
            call e%apply%setEnabled(.true.)
            call e%apply%setVisible(.not.e%commit_on_release)
            call load_handles(s)
            call sync_structure(s,.true.)
            e%restore_canvas=.not.s%canvas_only.and.s%viewport_aperture%width()<2*e%panel%width()
            if(e%restore_canvas)then
                e%previous_view=[s%yaw,s%pitch,s%zoom,s%pan_x,s%pan_y]
                call switch_canvas(s)
            end if
            call e%panel%show()
            if(.not.e%commit_on_release)call QTimer_singleShot(0,frame_lattice,s)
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
            e%commit_on_release=.false.
            e%pull_member=0
            e%pull_side=0
            e%pull_mode=0
            e%pull_anchor_set=.false.
            if(.not.e%pull_options%isNull())call e%pull_options%hide()
            e%revision=e%revision+1
            deallocate(e%draft,e%target)
            if(allocated(e%grab_weights))deallocate(e%grab_weights,e%grab_baseline)
            if(allocated(e%handles))deallocate(e%handles,e%weights)
            if(allocated(e%knot_values))deallocate(e%knot_values)
            call e%panel%hide()
            if(e%restore_canvas.and.s%canvas_only)then
                e%restore_canvas=.false.
                call switch_canvas(s%callback%workspace)
                s%yaw=e%previous_view(1)
                s%pitch=e%previous_view(2)
                s%zoom=e%previous_view(3)
                s%pan_x=e%previous_view(4)
                s%pan_y=e%previous_view(5)
                call s%surface%update()
            else
                call s%surface%QtfWidget%update()
            end if
        end associate
    end subroutine

    subroutine sync_lattice_preview(s)
        type(studio_t),intent(inout) :: s
        s%deformation%revision=s%deformation%revision+1
        call load_handles(s)
        call sync_structure(s,.false.)
        call sync_boundary_button(s)
        call s%surface%QtfWidget%update()
    end subroutine

    subroutine selected_boundary(s,member,side)
        type(studio_t),intent(in) :: s
        integer,intent(out) :: member,side
        member=0
        side=0
        if(.not.allocated(s%deformation%draft).or.s%selection%count()/=1)return
        associate(target=>s%selection%items(1),edit=>s%deformation%draft)
            if(target%category/=selection_patch.or.target%feature/=pick_face.or.target%rank/=3.or.edit%kind/=3)return
            if(target%item<1.or.target%item>6)return
            member=findloc(edit%ids,target%id,dim=1)
            if(member==0)return
            side=target%item
        end associate
    end subroutine selected_boundary

    subroutine sync_boundary_button(s)
        type(studio_t),intent(inout) :: s
        integer :: member,side
        logical :: pinned
        character(5),parameter :: names(6)=[character(5)::'U min','U max','V min','V max','W min','W max']
        call selected_boundary(s,member,side)
        associate(e=>s%deformation)
            call e%pin_boundary%setVisible(member>0)
            if(member==0)return
            pinned=.false.
            if(allocated(e%draft%boundary_pins))pinned=e%draft%boundary_pins(side,member)
            if(pinned)then
                call e%pin_boundary%setText('Unpin face · '//names(side))
                call e%pin_boundary%setAccessibleName('Unpin selected face, '//names(side))
            else
                call e%pin_boundary%setText('Pin face · '//names(side))
                call e%pin_boundary%setAccessibleName('Pin selected face, '//names(side))
            end if
        end associate
    end subroutine sync_boundary_button

    subroutine toggle_boundary_pin(data)
        class(*),optional,intent(inout) :: data
        type(deformation_edit),allocatable :: staged
        character(:),allocatable :: error
        integer :: member,side,patch_id
        logical :: pin
        select type(s=>data)
        type is(studio_t)
            call selected_boundary(s,member,side)
            if(member==0.or.s%deformation%drag)return
            associate(e=>s%deformation)
                pin=.true.
                if(allocated(e%draft%boundary_pins))pin=.not.e%draft%boundary_pins(side,member)
                allocate(staged,source=e%draft)
                patch_id=staged%ids(member)
                call set_deformation_boundary_pin(s%document,staged,patch_id,side,pin,error)
                if(len(error)==0)call preview_validated_deformation(s%document,staged,error)
                if(len(error)>0)then
                    call s%status%showMessage(error,5000,warning=.true.)
                    return
                end if
                call move_alloc(staged,e%draft)
                call e%apply%setEnabled(.true.)
            end associate
            call sync_lattice_preview(s)
            if(pin)then
                call s%status%showMessage('Face pinned for this deformation. You can still drag the gold handles.',4500)
            else
                call s%status%showMessage('Face released. Other face and control pins stay in place.',4000)
            end if
        end select
    end subroutine toggle_boundary_pin

    subroutine load_handles(s)
        type(studio_t),intent(inout) :: s
        associate(e=>s%deformation)
            e%sync=.true.
            e%handles=e%draft%lattice%volume%get_Xc()
            e%weights=e%draft%lattice%volume%get_Wc()
            if(size(e%weights)==0)then
                deallocate(e%weights)
                allocate(e%weights(size(e%handles,1)),source=1.0_rk)
            end if
            e%active=min(e%active,size(e%handles,1))
            call e%index%setRange(1,size(e%handles,1))
            call sync_fields(s)
        end associate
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
                call s%surface%QtfWidget%update()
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
        integer :: d
        associate(e=>s%deformation)
            e%sync=.true.
            call e%index%setValue(e%active)
            do d=1,3
                e%displayed(d)=display_length(e%handles(e%active,d),s%document%model_unit,e%unit)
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

    subroutine change_handles(s,delta,weight,change_weight)
        type(studio_t),intent(inout) :: s
        real(rk), intent(in) :: delta(3),weight
        logical, intent(in) :: change_weight
        character(:),allocatable :: error
        associate(e=>s%deformation)
            if(change_weight)then
                call change_lattice_handles(e%draft,e%handles,e%weights,e%active,e%mode%currentIndex(),delta,error,weight)
            else
                call change_lattice_handles(e%draft,e%handles,e%weights,e%active,e%mode%currentIndex(),delta,error)
            end if
            if(len(error)>0)then
                call e%apply%setEnabled(.false.)
                call s%status%showMessage(error,5000,warning=.true.)
                return
            end if
            call refresh(s)
        end associate
    end subroutine

    subroutine refresh(s,ready)
        type(studio_t),intent(inout) :: s
        logical,intent(out),optional :: ready
        character(:),allocatable :: error
        associate(e=>s%deformation)
            e%revision=e%revision+1
            call preview_deformation_edit(e%draft,error)
            if(present(ready))ready=len(error)==0
            call e%apply%setEnabled(len(error)==0)
            if(len(error)>0)call s%status%showMessage(error,5000,warning=.true.)
            call s%surface%QtfWidget%update()
        end associate
    end subroutine

    recursive subroutine edit_number(data)
        class(*),optional,intent(inout) :: data
        real(rk) :: delta(3),weight,values(4)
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
                delta=0.0_rk
                do i=1,3
                    if(values(i)==e%displayed(i))cycle
                    delta(i)=model_length(values(i),s%document%model_unit,e%unit)-e%handles(e%active,i)
                end do
                changed_weight=weight/=e%displayed(4)
                if(.not.changed_weight.and.all(delta==0.0_rk))then
                    call e%apply%setEnabled(.true.)
                    return
                end if
                e%displayed=values
                call change_handles(s,delta,weight,changed_weight)
            end associate
        end select
    end subroutine

    subroutine paint_lattice(p,s)
        type(QPainter),intent(inout) :: p
        type(studio_t),intent(in) :: s
        type(viewport_camera) :: camera
        real(rk),allocatable :: xy(:,:)
        real(rk) :: q(3),r,tip(2)
        integer :: i,j
        logical :: choose_controls
        character(:),allocatable :: caption
        type(QColor) :: free_marker,fixed_marker
        if(.not.prepare_camera(s,camera))return
        call p%save()
        associate(e=>s%deformation)
            call p%setPen(QPen(QColor(144,213,225),1.2_rk))
            do i=1,size(e%draft%ids)
                associate(wire=>e%draft%members(i)%wire)
                    xy=reshape([(project_vertex(camera,wire(j,:)),j=1,size(wire,1))],[3,size(wire,1)])
                end associate
                call paint_tensor_lines(p,xy,e%draft%resolution,e%draft%resolution>1,huge(1),e%draft%kind==3)
            end do
            if(e%pull_member>0)then
                if(.not.e%pull_anchor_set)then
                    call p%setPen(QPen(QColor('#9deaff')))
                    call p%drawText(24.0_rk,44.0_rk,'Click the exact spot on the selected face.')
                else
                    q=project_vertex(camera,e%pull_point+e%grab_delta)
                    call p%setPen(QPen(QColor('#1b303a'),1.8_rk))
                    call p%setBrush(QColor('#9deaff'))
                    call draw_dot(p,q(:2),5.0_rk)
                    if(e%drag)then
                        caption=trim(pull_labels(e%pull_mode))//' · '//number_text( &
                            display_length(norm2(e%grab_delta),s%document%model_unit,e%unit))
                        call p%setPen(QPen(QColor('#9deaff')))
                        call p%drawText(q(1)+13.0_rk,q(2)-7.0_rk,caption)
                    else
                        do i=1,size(pull_labels)
                            if(i==pull_face_normal.and.norm2(e%pull_normal)==0.0_rk)cycle
                            tip=pull_badge(q(:2),i)
                            call p%setPen(QPen(QColor('#567786'),1.1_rk))
                            call p%drawLine(q(1),q(2),tip(1),tip(2))
                            call p%setBrush(QColor('#203644'))
                            call draw_dot(p,tip,21.0_rk)
                            call p%setPen(QPen(QColor('#c7f1ff')))
                            caption=trim(pull_labels(i))
                            call p%drawText(tip(1)-3.4_rk*real(len(caption),rk),tip(2)+4.0_rk,caption)
                        end do
                    end if
                end if
                call p%restore()
                return
            end if
            xy=reshape([(project_vertex(camera,e%handles(i,:)),i=1,size(e%handles,1))],[3,size(e%handles,1)])
            call p%setPen(QPen(QColor(192,148,72),1.0_rk))
            call paint_tensor_lines(p,xy,e%draft%lattice%volume%get_nc(),[.true.,.true.,.true.],huge(1),.false.)
            call p%setBrush(QColor(244,181,75))
            do i=1,size(e%handles,1)
                call draw_dot(p,xy(:2,i),2.8_rk)
            end do
            call p%setBrush(QColor(255,244,197))
            call draw_dot(p,xy(:2,e%active),5.0_rk)
            if(allocated(e%grab_weights))then
                q=project_vertex(camera,e%grab_anchor+e%grab_delta)
                r=e%grab_radius*camera%scale
                if(r<2.0_rk*real(s%surface%width(),rk))then
                    call p%setPen(QPen(QColor(144,213,225),1.2_rk))
                    call p%setBrush(QColor(46,102,114,34))
                    call draw_dot(p,q(:2),r)
                end if
                call p%setBrush(QColor(255,244,197))
                call draw_dot(p,q(:2),5.0_rk)
            end if
            choose_controls=e%pin%isChecked()
            if(choose_controls.or.any(e%draft%pinned))then
                free_marker=QColor(70,174,205)
                fixed_marker=QColor(244,99,104)
                do i=1,size(e%draft%mapped,1)
                    if(e%draft%pinned(i))then
                        q=project_vertex(camera,e%draft%mapped(i,:))
                        call p%setBrush(fixed_marker)
                        call p%drawRect(q(1)-3.5_rk,q(2)-3.5_rk,7.0_rk,7.0_rk)
                    else if(choose_controls.and.e%draft%movable(i))then
                        q=project_vertex(camera,e%draft%mapped(i,:))
                        call p%setBrush(free_marker)
                        call draw_dot(p,q(:2),4.0_rk)
                    end if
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
            if(checked)call s%status%showMessage('Click a geometry control to pin or release it. Squares are fixed.')
            call s%surface%QtfWidget%update()
            end associate
        end select
    end subroutine

    subroutine grab_mode_changed(i,data)
        integer,intent(in) :: i
        class(*),optional,intent(inout) :: data
        select type(s=>data)
        type is(studio_t)
            if(s%deformation%sync.or..not.allocated(s%deformation%draft).or.i==0)return
            call s%deformation%pin%setChecked(.false.)
            call s%status%showMessage('Drag anywhere on the preview surface. Pinned controls stay fixed.',4500)
        end select
    end subroutine grab_mode_changed

    subroutine press_lattice(s,event)
        type(studio_t),intent(inout) :: s
        type(QMouseEvent),intent(in) :: event
        type(viewport_camera) :: camera
        real(rk) :: q(3),dist,best,depth,query(3),normalized(3)
        integer :: i,hit,n,member,side,mode
        logical :: pin,state
        character(:),allocatable :: error
        if(allocated(s%deformation%grab_weights))return
        if(.not.prepare_camera(s,camera))return
        associate(e=>s%deformation)
            e%last=[event%x(),event%y()]
            e%drag_basis(:,1)=[camera%yaw_cos,-camera%yaw_sin,0.0_rk]/camera%scale
            e%drag_basis(:,2)=[-camera%pitch_sin*camera%yaw_sin, &
                -camera%pitch_sin*camera%yaw_cos,-camera%pitch_cos]/camera%scale
            e%drag=.false.
            pin=e%pin%isChecked()
            mode=e%grab_mode%currentIndex()

            if(e%pull_member>0)then
                call press_surface_pull(s,camera)
                return
            end if
            if(.not.pin.and.mode>0)then
                if(.not.any(e%draft%movable.and..not.e%draft%pinned))return
                call pick_deformation_surface(s,camera,e%last,query,member,side,normalized)
                if(member==0)return
                if(allocated(e%draft%boundary_pins))then
                    if(e%draft%boundary_pins(side,member))then
                        call s%status%showMessage('That face is pinned. Grab an unpinned face.',4000)
                        return
                    end if
                end if
                e%grab_radius=merge(0.7_rk,1.3_rk,mode==1)*maxval(maxval(e%handles,dim=1)-minval(e%handles,dim=1))
                call prepare_surface_grab(s%document,e%draft,member,side,query,e%grab_radius, &
                    e%grab_anchor,e%grab_weights,error,normalized)
                if(len(error)>0)then
                    call s%status%showMessage(error,5000,warning=.true.)
                    return
                end if
                e%grab_baseline=e%handles
                e%grab_start=e%last
                e%grab_sample_current=.false.
                e%grab_delta=0.0_rk
                e%drag=.true.
                call s%surface%QtfWidget%update()
                return
            end if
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
                if(allocated(e%draft%direct_pins))state=.not.e%draft%direct_pins(hit)
                call pin_geometry_control(e%draft,hit,state)
                call refresh(s)
            else
                e%drag=.true.
                e%active=hit
                call sync_fields(s)
                call s%surface%QtfWidget%update()
            end if
        end associate
    end subroutine

    subroutine press_surface_pull(s,camera)
        type(studio_t),intent(inout) :: s
        type(viewport_camera),intent(in) :: camera
        real(rk) :: query(3),normalized(3),p(3),direction(3),scale,length,shown_radius
        integer :: member,side,mode,i
        logical :: valid
        character(:),allocatable :: error

        associate(e=>s%deformation)
            mode=0
            if(e%pull_anchor_set)then
                p=project_vertex(camera,e%pull_point)
                do i=1,size(pull_labels)
                    if(i==pull_face_normal.and.norm2(e%pull_normal)==0.0_rk)cycle
                    if(norm2(pull_badge(p(:2),i)-e%last)>21.0_rk)cycle
                    mode=i
                    exit
                end do
            end if
            if(mode==0)then
                call pick_deformation_surface(s,camera,e%last,query,member,side,normalized)
                if(member/=e%pull_member.or.side/=e%pull_side)return
                call surface_pull_frame(s%document,e%draft,member,side,e%pull_point,e%pull_normal,e%pull_uv, &
                    error,site=normalized,site_valid=valid)
                e%pull_anchor_set=valid
                if(valid)then
                    call s%status%showMessage('Choose influence and drag your direction handle.',4500)
                else
                    call s%status%showMessage(error,4500,warning=.true.)
                end if
                call s%surface%QtfWidget%update()
                return
            end if

            if(.not.parse_parameter_number(e%decimal,e%pull_radius%text(),shown_radius))then
                call s%status%showMessage('Enter a positive influence radius or choose Fit radius.',4500)
                return
            end if
            e%grab_radius=model_length(shown_radius,s%document%model_unit,e%unit)
            if(e%grab_radius<=0.0_rk.or..not.ieee_is_finite(e%grab_radius))then
                call s%status%showMessage('Enter a finite positive influence radius.',4500)
                return
            end if
            direction=0.0_rk
            select case(mode)
            case(pull_face_normal)
                direction=e%pull_normal
            case(3:5)
                direction(mode-2)=1.0_rk
            case(pull_custom)
                do i=1,3
                    if(parse_parameter_number(e%decimal,e%pull_vector(i)%text(),direction(i)))cycle
                    call s%status%showMessage('Enter X, Y and Z for the Vector handle, including any zeros.',4500)
                    return
                end do
            case(pull_view)
                continue
            case default
                return
            end select
            if(mode/=pull_view)then
                scale=maxval(abs(direction))
                if(scale<=0.0_rk.or..not.ieee_is_finite(scale))then
                    call s%status%showMessage('Choose a finite, nonzero direction vector.',4500)
                    return
                end if
                direction=direction/scale
                length=norm2(direction)
                direction=direction/length
                call pull_screen_axis(camera,e%pull_point,direction,e%pull_screen_axis,e%pull_pixels_per_unit)
            end if
            call prepare_surface_grab(s%document,e%draft,e%pull_member,e%pull_side,e%pull_point,e%grab_radius, &
                e%grab_anchor,e%grab_weights,error,e%pull_uv)
            if(len(error)>0)then
                call s%status%showMessage(error,5000,warning=.true.)
                return
            end if
            e%pull_point=e%grab_anchor
            e%pull_mode=mode
            e%pull_direction=direction
            e%grab_baseline=e%handles
            e%grab_start=e%last
            e%grab_sample_current=.false.
            e%grab_delta=0.0_rk
            e%drag=.true.
            if(mode==pull_view)then
                call s%status%showMessage('Free drag in the view plane. Release to keep it.',4500)
            else
                call s%status%showMessage('Drag along the chosen direction. Edge-on: drag up or down for depth.',4500)
            end if
            call s%surface%QtfWidget%update()
        end associate
    end subroutine press_surface_pull

    subroutine drag_lattice(s,event)
        type(studio_t),intent(inout) :: s
        type(QMouseEvent),intent(in) :: event
        real(rk) :: pos(2),d(2),delta(3)
        logical :: ready
        character(:),allocatable :: error
        pos=[event%x(),event%y()]
        d=pos-s%deformation%last
        if(all(d==0.0_rk))return
        s%deformation%last=pos
        if(allocated(s%deformation%grab_weights))d=pos-s%deformation%grab_start
        delta=matmul(s%deformation%drag_basis,d)
        if(allocated(s%deformation%grab_weights))then

            associate(e=>s%deformation)
                if(e%pull_member>0.and.e%pull_mode/=pull_view)then
                    delta=e%pull_direction*dot_product(d,e%pull_screen_axis)/e%pull_pixels_per_unit
                end if
                if(e%grab_sample_current.and.all(delta==e%grab_delta))return
                e%grab_sample_current=.false.
                call e%draft%lattice%move_grab(e%grab_baseline,e%grab_weights,delta,error)
                if(len(error)>0)return
                e%grab_delta=delta
                e%handles=e%draft%lattice%volume%get_Xc()
            end associate
            call refresh(s,ready)
            s%deformation%grab_sample_current=ready
        else
            call change_handles(s,delta,1.0_rk,.false.)
        end if
        call sync_fields(s)
    end subroutine

    subroutine finish_lattice_drag(s,commit)
        type(studio_t),intent(inout),target :: s
        procedure(live_grab_commit_handler),optional :: commit
        character(:),allocatable :: error,recovery

        associate(e=>s%deformation)
            e%drag=.false.
            if(.not.allocated(e%grab_weights))return
            if(present(commit).and.e%commit_on_release.and.any(e%grab_delta/=0.0_rk))then
                ! The live publish stages and validates linked geometry before changing the document.
                call commit(s,error)
                if(.not.allocated(e%draft))then
                    if(len(error)>0)call s%status%showMessage(error,6000,warning=.true.)
                    return
                end if
            else
                call preview_validated_deformation(s%document,e%draft,error)
            end if
            if(len(error)>0)then
                call e%draft%lattice%move_grab(e%grab_baseline,e%grab_weights,[0.0_rk,0.0_rk,0.0_rk],recovery)
                if(len(recovery)==0)call preview_deformation_edit(e%draft,recovery)
                e%grab_delta=0.0_rk
                call e%apply%setEnabled(len(recovery)==0)
                call s%status%showMessage(error,6000,warning=.true.)
            else
                call e%apply%setEnabled(.true.)
            end if
            deallocate(e%grab_weights,e%grab_baseline)
        end associate
        call sync_lattice_preview(s)
        call sync_fields(s)
    end subroutine finish_lattice_drag

    subroutine cancel(data)
        class(*),optional,intent(inout) :: data
        select type(s=>data)
        type is(studio_t)
            call close_deformation_controls(s)
            call s%status%showMessage('Free-form deformation cancelled',2500)
        end select
    end subroutine
end module studio_viewport_deformation
