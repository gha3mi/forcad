! Native Qt editors for the four ForCAD construction operations.
module studio_construction_dialog
    use studio_construction_draft, only: construction_draft,prepare_single_draft,section_preview
    use studio_forcad, only: studio_native_patch,multipatch_join
    use qt, only: QDialogButtonBox_ActionRole
    use studio_signals, only: connect_notification
    use studio_status_hints, only: set_status_hint, publish_window_status
    use qt, only: Qt_ItemIsEnabled, Qt_ItemIsSelectable, Qt_ItemIsEditable
    use qt, only: QButtonGroup, QCheckBox, QComboBox, QDialog, QDialog_Accepted, QDialogButtonBox, QDialogButtonBox_AcceptRole, &
        QDialogButtonBox_Cancel, QGridLayout, QHBoxLayout, QLabel, QLineEdit, QTableWidget, QTableWidgetItem, QPushButton, &
        QRegularExpressionValidator, QSizePolicy_Fixed, QSizePolicy_Ignored, QSpinBox, QVBoxLayout, QWidget
    use studio_icons, only: line_icon
    use studio_theme, only: studio_frame_edge, studio_selected_fill, studio_style_primary
    use studio_forcad, only: rk, extrude_operation, revolve_operation, sweep_operation, loft_operation
    use studio_single_patch, only: studio_patch_catalog, single_patch_available, single_patch_count, single_patch_name
    use studio_single_patch, only: read_patch_inspection,patch_inspection
    use studio_parameter_editor, only: parse_parameter_number,parameter_number_pattern
    use studio_construction, only: construction_names,construction_actions,publish_selected_construction,profile_dimension,construction_axis,construction_normal,resolve_construction_profile
    use studio_selection, only: selection_target_t,selection_set_t,selection_patch,pick_edge,pick_face,pick_vertex
    use forcad, only: coordinate_frame,nurbs_curve,nurbs_surface
    use studio_document, only: studio_document_t
    use studio_multipatch_collection, only: count_multipatches,multipatch_contains,extend_assembly_face
    use studio_presentation_text, only: integer_text,number_text
    use studio_units, only: unitless,model_length,length_caption
    implicit none(type, external)
    private
    public :: create_studio_construction,construction_choices,construction_target_label,axis_maps,map_labels

    character(len=3),parameter :: axes='XYZ'
    integer,parameter :: axis_maps(2,8)=reshape([1,2,-1,2,1,-2,-1,-2,2,1,-2,1,2,-1,-2,-1],[2,8])
    character(10),parameter :: map_labels(8)=[character(10)::'U, V','−U, V','U, −V','−U, −V','V, U','−V, U','V, −U','−V, −U']

    type :: construction_editor
        type(QDialog) :: dialog
        type(QComboBox) :: source,spine,axis_mode,assembly
        type(QComboBox) :: orientation,sweep_mode,spacing
        integer,allocatable :: orientation_by_source(:)
        type(QCheckBox) :: matched,custom_attachment,place_xy
        type(QLineEdit) :: tolerance,attachment(3),reference(3),distance
        type(coordinate_frame) :: frame
        type(studio_document_t),pointer :: document=>null()
        type(selection_set_t) :: selection
        type(selection_target_t),allocatable :: sources(:),paths(:),axis_refs(:)
        integer,allocatable :: assembly_ids(:)
        type(QTableWidget) :: sections
        character(128),allocatable :: parameter_by_source(:)
        integer,allocatable :: xy_by_source(:)
        integer :: frame_axis_first=0
        type(QSpinBox) :: degree
        type(QLineEdit) :: name,vector(3),axis_point(3),angle
        type(QWidget) :: reference_values
        type(QLabel) :: reference_caption,direction_caption,tolerance_caption
        type(QLabel) :: result_label
        type(construction_draft),allocatable :: draft
        logical :: previewing=.false.
        type(QPushButton) :: preview
        type(QPushButton) :: kinds(2),apply,add_section,remove_section,up,down
        type(QRegularExpressionValidator) :: decimal
        type(studio_patch_catalog), pointer :: catalog=>null()
        integer,allocatable :: source_ids(:),spine_ids(:),section_ids(:)
        integer :: operation=0,profile_kind=0,created_kind=0,first_variant=1,model_unit=unitless,display_unit=unitless
        logical :: updating=.false.,has_point_pair=.false.
    end type construction_editor
contains
    integer function create_studio_construction(parent,operation,active_kind,active_variant,model_unit,display_unit,first_variant,catalog,selection,document,preview) result(kind)
        class(QWidget),intent(in) :: parent
        integer,intent(in) :: operation,active_kind,active_variant
        integer,intent(in),optional :: model_unit,display_unit,first_variant
        type(studio_patch_catalog), intent(inout), target, optional :: catalog
        type(selection_set_t),intent(in),optional :: selection
        type(studio_document_t),intent(inout),target,optional :: document
        type(construction_draft),allocatable,intent(out),optional :: preview
        type(construction_editor),target :: editor
        type(QVBoxLayout) :: body
        type(QHBoxLayout) :: header,types
        type(QButtonGroup) :: group
        type(QGridLayout) :: form
        type(QLabel) :: heading
        type(QDialogButtonBox) :: buttons
        character(:),allocatable :: title,instructions
        integer :: start_kind,i,preferred_source,id
        character(7),parameter :: profile_types(2)=[character(7)::'Curve','Surface']

        kind=0
        if(operation<1.or.operation>size(construction_names))return
        editor%operation=operation
        if(present(catalog))editor%catalog=>catalog
        if(present(document))then
            editor%document=>document
            editor%frame=document%frames%current()
            editor%catalog=>document%patches
        end if
        if(present(selection))editor%selection=selection
        if(present(first_variant))editor%first_variant=first_variant
        if(present(model_unit))editor%model_unit=model_unit
        if(present(display_unit))editor%display_unit=display_unit
        title=trim(construction_names(operation))
        start_kind=1
        if(active_kind==2)start_kind=2
        preferred_source=0
        do i=1,editor%selection%count()
            id=profile_dimension(editor%selection%items(i))
            if(id<1.or.id>2)cycle
            if(is_axis_point(editor,editor%selection%items(i)))cycle
            start_kind=id
            preferred_source=i
            exit
        end do
        allocate(editor%section_ids(0))
        editor%dialog=QDialog(parent)
        call editor%dialog%setObjectName('studioConstructionDialog')
        call editor%dialog%setWindowTitle(title)
        call editor%dialog%setMinimumWidth(490)
        editor%decimal=QRegularExpressionValidator(parameter_number_pattern,editor%dialog)
        body=QVBoxLayout(editor%dialog)
        call body%setContentsMargins(18,16,18,16)
        call body%setSpacing(10)

        header=QHBoxLayout()
        heading=QLabel(title,editor%dialog)
        call heading%setObjectName('studioDialogTitle')
        call header%addWidget(heading,1)
        editor%result_label=QLabel('',editor%dialog)
        call editor%result_label%setObjectName('studioConstructionResult')
        call editor%result_label%setStyleSheet('color:#d4eeeb; background:'//studio_selected_fill//'; padding:5px 9px;')
        call header%addWidget(editor%result_label)
        call body%addLayout(header)
        select case(operation)
        case(extrude_operation)
            instructions='Extend the profile by an exact XYZ displacement.'
        case(revolve_operation)
            instructions='Rotate the profile around an axis. Enter a signed angle up to one full turn.'
        case(sweep_operation)
            instructions='Choose how the section travels along the rail. Preview its start, middle and end.'
        case(loft_operation)
            instructions='Interpolate compatible sections in the order shown, from first to last.'
        case default
            instructions=title
        end select
        call set_status_hint(editor%dialog,instructions)

        form=QGridLayout()
        call form%setColumnStretch(1,1)
        call form%setSpacing(8)
        group=QButtonGroup(editor%dialog)
        call group%setExclusive(.true.)
        types=QHBoxLayout()
        call types%setSpacing(4)
        do i=1,size(profile_types)
            editor%kinds(i)=QPushButton(trim(profile_types(i)),editor%dialog)
            call editor%kinds(i)%setObjectName('studioConstruction'//trim(profile_types(i)))
            call editor%kinds(i)%setCheckable(.true.)
            call editor%kinds(i)%setProperty('autoDefault',.false.)
            call group%addButton(editor%kinds(i),i)
            call types%addWidget(editor%kinds(i),1)
        end do
        call form%addWidget(QLabel('Input type',editor%dialog),0,0)
        call form%addLayout(types,0,1)
        editor%name=QLineEdit(parent=editor%dialog)
        call editor%name%setObjectName('studioConstructionName')
        call editor%name%setProperty('accessibleName','Result name')
        call editor%name%setText(next_name(title,editor%catalog))
        call form%addWidget(QLabel('Name',editor%dialog),1,0)
        call form%addWidget(editor%name,1,1)
        editor%source=QComboBox(editor%dialog)
        call editor%source%setObjectName('studioConstructionSource')
        call editor%source%setSizePolicy(QSizePolicy_Ignored,QSizePolicy_Fixed)
        if(operation==loft_operation)then
            call add_loft_fields(editor,form)
        else
            call editor%source%setProperty('accessibleName','Profile patch')
            call form%addWidget(QLabel('Profile',editor%dialog),2,0)
            call form%addWidget(editor%source,2,1)
        end if
        editor%place_xy=QCheckBox('Place XY profile on the working plane',editor%dialog)
        call editor%place_xy%setObjectName('studioConstructionPlaceXY')
        call form%addWidget(editor%place_xy,9,1)
        if(associated(editor%document))then
            call header%addWidget(QLabel(editor%document%frames%name_at(editor%document%frames%active),editor%dialog))
        end if
        select case(operation)
        case(extrude_operation)
            call add_vector(editor%dialog,form,3,length_caption('Displacement',display_unit), &
                'Vector',editor%vector,['0','0','1'])
            call add_axis_choices(editor,form,4)
            editor%distance=QLineEdit(parent=editor%dialog)
            call editor%distance%setText('1')
            call form%addWidget(QLabel(length_caption('Signed distance',display_unit)),5,0)
            call form%addWidget(editor%distance,5,1)
            editor%assembly=QComboBox(editor%dialog)
            call editor%assembly%setAccessibleName('Add to assembly')
            call form%addWidget(QLabel('Result'),6,0)
            call form%addWidget(editor%assembly,6,1)
        case(revolve_operation)
            call add_vector(editor%dialog,form,3,length_caption('Axis point',display_unit), &
                'Axis',editor%axis_point,['0','0','0'])
            call add_vector(editor%dialog,form,4,'Axis direction','Vector',editor%vector,['0','0','1'])
            editor%angle=QLineEdit(parent=editor%dialog)
            call editor%angle%setObjectName('studioConstructionAngle')
            call editor%angle%setProperty('accessibleName','Revolution angle in degrees')
            call editor%angle%setMaxLength(128)
            call editor%angle%setText('90')
            call form%addWidget(QLabel('Angle (°)',editor%dialog),5,0)
            call form%addWidget(editor%angle,5,1)
            call add_axis_choices(editor,form,6)
        case(sweep_operation)
            editor%spine=QComboBox(editor%dialog)
            call editor%spine%setObjectName('studioConstructionSpine')
            call editor%spine%setProperty('accessibleName','Sweep path curve')
            call editor%spine%setSizePolicy(QSizePolicy_Ignored,QSizePolicy_Fixed)
            call fill_patch_picker(editor,editor%spine,1,0,editor%spine_ids,editor%paths)
            if(active_kind==1.and.size(editor%spine_ids)>1)then
                if(editor%paths(1)%id==active_variant)call editor%spine%setCurrentIndex(1)
            end if
            do i=1,editor%selection%count()
                if(i==preferred_source)cycle
                if(is_axis_point(editor,editor%selection%items(i)))cycle
                id=find_source(editor%paths,editor%selection%items(i))
                if(id==0)cycle
                call editor%spine%setCurrentIndex(id-1)
                exit
            end do
            call form%addWidget(QLabel('Path',editor%dialog),3,0)
            call form%addWidget(editor%spine,3,1)
            editor%custom_attachment=QCheckBox(length_caption('Set attachment point',display_unit),editor%dialog)
            call add_vector(editor%dialog,form,4,length_caption('Attachment',display_unit),'Attach',editor%attachment,['0','0','0'],editor%custom_attachment)
            editor%sweep_mode=QComboBox(editor%dialog)
            call editor%sweep_mode%setObjectName('studioConstructionSweepMode')
            call editor%sweep_mode%addItem('Keep orientation')
            call editor%sweep_mode%addItem('Minimum twist')
            call editor%sweep_mode%addItem('Fixed reference')
            call form%addWidget(QLabel('Orientation',editor%dialog),5,0)
            call form%addWidget(editor%sweep_mode,5,1)
            editor%tolerance=QLineEdit(parent=editor%dialog)
            call editor%tolerance%setText('0.01')
            editor%tolerance_caption=QLabel(length_caption('Tolerance',display_unit),editor%dialog)
            call form%addWidget(editor%tolerance_caption,6,0)
            call form%addWidget(editor%tolerance,6,1)
            call add_axis_choices(editor,form,7)
            call add_vector(editor%dialog,form,8,'Reference vector','Frame',editor%reference,['0','0','1'], &
                container=editor%reference_values,caption_widget=editor%reference_caption)
        case(loft_operation)
            editor%matched=QCheckBox('Match section degrees and knots',editor%dialog)
            call editor%matched%setChecked(.true.)
            call form%addWidget(editor%matched,5,1)
            editor%orientation=QComboBox(editor%dialog)
            call editor%orientation%setObjectName('studioConstructionOrientation')
            call form%addWidget(QLabel('Section axes'),6,0)
            call form%addWidget(editor%orientation,6,1)
            editor%spacing=QComboBox(editor%dialog)
            call editor%spacing%setObjectName('studioConstructionSpacing')
            call editor%spacing%addItem('Uniform')
            call editor%spacing%addItem('Custom')
            call form%addWidget(QLabel('Section spacing',editor%dialog),7,0)
            call form%addWidget(editor%spacing,7,1)
        case default
            continue
        end select
        call body%addLayout(form)
        buttons=QDialogButtonBox(QDialogButtonBox_Cancel,editor%dialog)
        if(present(preview))then
            editor%preview=buttons%addButton('Preview',QDialogButtonBox_ActionRole)
            call editor%preview%setObjectName('studioConstructionPreview')
            call set_status_hint(editor%preview,'Preview this construction in the viewport before applying it')
            call editor%preview%clicked%connect(on_preview,editor)
        end if
        editor%apply=buttons%addButton(title,QDialogButtonBox_AcceptRole)
        call editor%apply%setIcon(line_icon(76+operation))
        call editor%apply%setIconSize(17,17)
        call editor%apply%setObjectName('studioConstructionApply')
        call editor%apply%setDefault(.true.)
        call studio_style_primary(editor%apply)
        call body%addWidget(buttons)

        call load_profile_kind(editor,start_kind,merge(active_variant,0,active_kind==start_kind))
        do i=1,editor%selection%count()
            id=find_source(editor%sources,editor%selection%items(i))
            if(id<1)cycle
            if(i==preferred_source)call editor%source%setCurrentIndex(id-1)
            if(operation==loft_operation)then
                if(.not.any(editor%section_ids==id))editor%section_ids=[editor%section_ids,id]
            end if
        end do
        if(operation==loft_operation)then
            if(size(editor%section_ids)==0.and.active_kind==start_kind)then
                id=find_source(editor%sources,selection_target_t(selection_patch,active_variant,active_kind))
                if(id>0)editor%section_ids=[id]
            end if
            call refresh_sections(editor,0)
        end if
        if(operation==extrude_operation.or.operation==revolve_operation)then
            call connect_notification(editor%axis_mode%currentIndexChanged,update_fields,editor)
            call connect_notification(editor%source%currentIndexChanged,update_fields,editor)
        else if(operation==sweep_operation)then
            call connect_notification(editor%axis_mode%currentIndexChanged,update_fields,editor)
            call connect_notification(editor%sweep_mode%currentIndexChanged,update_fields,editor)
            call connect_notification(editor%custom_attachment%toggled,update_fields,editor)
            call connect_notification(editor%source%currentIndexChanged,update_fields,editor)
        end if
        call update_fields(editor)
        call group%idClicked%connect(on_kind_changed,editor)
        if(operation==loft_operation)then
            call connect_notification(editor%source%currentIndexChanged,on_picker_changed,editor)
            call editor%sections%currentCellChanged%connect(on_section_cell_selected,editor)
            call editor%sections%cellChanged%connect(on_section_cell_changed,editor)
            call connect_notification(editor%spacing%currentIndexChanged,on_spacing_changed,editor)
            call connect_notification(editor%matched%toggled,on_picker_changed,editor)
            call editor%orientation%currentIndexChanged%connect(on_orientation_changed,editor)
            call editor%add_section%clicked%connect(on_add_section,editor)
            call editor%remove_section%clicked%connect(on_remove_section,editor)
            call editor%up%clicked%connect(on_move_up,editor)
            call editor%down%clicked%connect(on_move_down,editor)
        end if
        call connect_notification(editor%name%textChanged,input_changed,editor)
        if(operation==extrude_operation.or.operation==revolve_operation)then
            do i=1,3
                call connect_notification(editor%vector(i)%textChanged,input_changed,editor)
            end do
        end if
        if(operation==revolve_operation)then
            do i=1,3
                call connect_notification(editor%axis_point(i)%textChanged,input_changed,editor)
            end do
            call connect_notification(editor%angle%textChanged,input_changed,editor)
        end if
        call buttons%accepted%connect(on_create,editor)
        call buttons%rejected%connect(on_cancel,editor)
        if(editor%dialog%exec()==QDialog_Accepted)then
            if(allocated(editor%draft).and.present(preview))then
                call move_alloc(editor%draft,preview)
            else
                kind=editor%created_kind
            end if
        end if
        call editor%dialog%delete()
    end function create_studio_construction

    subroutine add_vector(parent,form,row,caption,prefix,fields,defaults,toggle,container,caption_widget)
        type(QWidget),optional,intent(out) :: container
        type(QLabel),optional,intent(out) :: caption_widget
        class(QWidget),intent(in) :: parent
        type(QGridLayout),intent(inout) :: form
        integer,intent(in) :: row
        character(*),intent(in) :: caption,prefix,defaults(3)
        type(QLineEdit),intent(out) :: fields(3)
        type(QCheckBox),intent(in),optional :: toggle
        type(QHBoxLayout) :: values
        type(QLabel) :: axis_label
        integer :: i

        if(present(container))then
            container=QWidget(parent)
            values=QHBoxLayout(container)
            call values%setContentsMargins(0,0,0,0)
        else
            values=QHBoxLayout()
        end if
        call values%setSpacing(5)
        do i=1,3
            axis_label=QLabel(axes(i:i),parent)
            call axis_label%setProperty('dialogRole','detail')
            call values%addWidget(axis_label)
            fields(i)=QLineEdit(parent=parent)
            call fields(i)%setObjectName('studioConstruction'//prefix//axes(i:i))
            call fields(i)%setProperty('accessibleName',caption//' '//axes(i:i))
            call fields(i)%setMaxLength(128)
            call fields(i)%setMinimumHeight(27)
            call fields(i)%setText(defaults(i))
            call values%addWidget(fields(i),1)
        end do
        if(present(toggle))then
            call form%addWidget(toggle,row,0)
        else if(present(caption_widget))then
            caption_widget=QLabel(caption,parent)
            call form%addWidget(caption_widget,row,0)
        else
            call form%addWidget(QLabel(caption,parent),row,0)
        end if
        if(present(container))then
            call form%addWidget(container,row,1)
        else
            call form%addLayout(values,row,1)
        end if
    end subroutine add_vector

    subroutine add_loft_fields(editor,form)
        type(construction_editor),intent(inout) :: editor
        type(QGridLayout),intent(inout) :: form
        type(QHBoxLayout) :: picker,list_row,degree_row
        type(QVBoxLayout) :: tools
        type(QLabel) :: automatic

        picker=QHBoxLayout()
        call editor%source%setProperty('accessibleName','Available section patch')
        call picker%addWidget(editor%source,1)
        editor%add_section=QPushButton('Add')
        call editor%add_section%setProperty('autoDefault',.false.)
        call editor%add_section%setObjectName('studioConstructionAddSection')
        call editor%add_section%setProperty('accessibleName','Add the selected patch to the section order')
        call picker%addWidget(editor%add_section)
        call form%addWidget(QLabel('Section',editor%dialog),2,0)
        call form%addLayout(picker,2,1)

        editor%sections=QTableWidget(0,2,editor%dialog)
        call editor%sections%setHorizontalHeaderLabels([character(12)::'Section','Parameter'])
        call editor%sections%setColumnWidth(0,200)
        call editor%sections%setColumnWidth(1,90)
        call editor%sections%setObjectName('studioConstructionSections')
        call editor%sections%setStyleSheet('background:#141f27; border:1px solid '//studio_frame_edge//'; padding:5px;')
        call editor%sections%setProperty('accessibleName','Loft sections in order')
        call editor%sections%setMinimumHeight(126)
        call editor%sections%setMaximumHeight(150)
        editor%up=QPushButton('Move up')
        call editor%up%setProperty('autoDefault',.false.)
        call editor%up%setObjectName('studioConstructionSectionUp')
        editor%down=QPushButton('Move down')
        call editor%down%setProperty('autoDefault',.false.)
        call editor%down%setObjectName('studioConstructionSectionDown')
        editor%remove_section=QPushButton('Remove')
        call editor%remove_section%setProperty('autoDefault',.false.)
        call editor%remove_section%setObjectName('studioConstructionRemoveSection')
        tools=QVBoxLayout()
        call tools%setSpacing(4)
        call tools%addWidget(editor%up)
        call tools%addWidget(editor%down)
        call tools%addWidget(editor%remove_section)
        call tools%addStretch()
        list_row=QHBoxLayout()
        call list_row%addWidget(editor%sections,1)
        call list_row%addLayout(tools)
        call form%addWidget(QLabel('Order',editor%dialog),3,0)
        call form%addLayout(list_row,3,1)

        editor%degree=QSpinBox(editor%dialog)
        call editor%degree%setObjectName('studioConstructionDegree')
        call editor%degree%setProperty('accessibleName','Loft degree, zero for automatic')
        call editor%degree%setRange(0,1)
        call editor%degree%setValue(0)
        automatic=QLabel('0 = Automatic',editor%dialog)
        call automatic%setProperty('dialogRole','detail')
        degree_row=QHBoxLayout()
        call degree_row%addWidget(editor%degree)
        call degree_row%addWidget(automatic,1)
        call form%addWidget(QLabel('Loft degree',editor%dialog),4,0)
        call form%addLayout(degree_row,4,1)
    end subroutine add_loft_fields

    integer function find_source(options,target) result(id)
        type(selection_target_t),intent(in) :: options(:),target
        integer :: i
        id=0
        do i=1,size(options)
            associate(t=>options(i))
                if(t%rank/=target%rank.or.t%id/=target%id.or.t%feature/=target%feature.or.t%item/=target%item)cycle
            end associate
            id=i
            return
        end do
    end function

    function construction_target_label(catalog,target) result(text)
        type(studio_patch_catalog),intent(in),optional :: catalog
        type(selection_target_t),intent(in) :: target
        character(:),allocatable :: text
        text=single_patch_name(target%rank,target%id,catalog)
        select case(target%feature)
        case(pick_face)
            text=text//' · Face '//integer_text(target%item)
        case(pick_edge)
            text=text//' · Edge '//integer_text(target%item)
        case(pick_vertex)
            text=text//' · Vertex '//integer_text(target%item)
        case default
            return
        end select
    end function

    function construction_choices(catalog,selection,first,rank) result(options)
        type(studio_patch_catalog),intent(in),optional :: catalog
        type(selection_set_t),intent(in) :: selection
        integer,intent(in) :: first,rank
        type(selection_target_t),allocatable :: options(:)
        logical,allocatable :: listed(:)
        integer :: i,n,used
        n=single_patch_count(rank,catalog)
        allocate(listed(n),source=.false.)
        allocate(options(n+selection%count()))
        used=0
        do i=1,selection%count()
            associate(t=>selection%items(i))
                if(profile_dimension(t)/=rank.or.t%id<first)cycle
                if(.not.single_patch_available(t%rank,t%id,catalog))cycle
                if(t%feature==0)listed(t%id)=.true.
                used=used+1
                options(used)=t
            end associate
        end do
        do i=first,n
            if(listed(i).or..not.single_patch_available(rank,i,catalog))cycle
            used=used+1
            options(used)=selection_target_t(selection_patch,i,rank)
        end do
        options=options(:used)
    end function

    subroutine fill_patch_picker(editor,picker,kind,preferred,ids,options)
        type(construction_editor),intent(in) :: editor
        type(QComboBox),intent(inout) :: picker
        integer,intent(in) :: kind,preferred
        integer,allocatable,intent(out) :: ids(:)
        type(selection_target_t),allocatable,intent(out) :: options(:)
        integer :: i
        options=construction_choices(editor%catalog,editor%selection,editor%first_variant,kind)
        ids=[(i,i=1,size(options))]
        call picker%clear()
        do i=1,size(options)
            call picker%addItem(construction_target_label(editor%catalog,options(i)))
        end do
        i=find_source(options,selection_target_t(selection_patch,preferred,kind))
        if(size(options)>0)call picker%setCurrentIndex(max(0,i-1))
    end subroutine

    logical function is_axis_point(editor,target) result(point)
        type(construction_editor),intent(in) :: editor
        type(selection_target_t),intent(in) :: target
        type(patch_inspection) :: data

        point=target%category==selection_patch.and.target%feature==pick_vertex
        if(point.or.target%category/=selection_patch.or.target%rank/=1.or.target%feature/=0)return
        if(.not.associated(editor%catalog))return
        call read_patch_inspection(1,target%id,editor%catalog,data,0,0,0,0)
        point=data%valid.and.data%control_count==1
    end function is_axis_point

    subroutine add_axis_choices(editor,form,row)
        type(construction_editor),intent(inout) :: editor
        type(QGridLayout),intent(inout) :: form
        integer,intent(in) :: row
        integer :: i,n,used
        logical,allocatable :: points(:)
        editor%axis_mode=QComboBox(editor%dialog)
        call editor%axis_mode%setObjectName('studioConstructionAxisMode')
        if(associated(editor%document))then
            call editor%axis_mode%addItem('XYZ vector · '//editor%document%frames%name_at(editor%document%frames%active))
        else
            call editor%axis_mode%addItem('XYZ vector')
        end if
        if(editor%operation==extrude_operation)call editor%axis_mode%addItem('Planar face normal')
        n=editor%selection%count()
        allocate(editor%axis_refs(n),points(n))
        do i=1,n
            points(i)=is_axis_point(editor,editor%selection%items(i))
        end do
        used=0
        editor%has_point_pair=count(points)==2
        if(editor%has_point_pair)then
            editor%axis_refs(:2)=pack(editor%selection%items,points)
            call editor%axis_mode%addItem('Two points · '//construction_target_label(editor%catalog,editor%axis_refs(1))//' → '//construction_target_label(editor%catalog,editor%axis_refs(2)))
            used=2
        end if
        do i=1,n
            associate(t=>editor%selection%items(i))
                if(points(i).or.profile_dimension(t)/=1)cycle
                used=used+1
                editor%axis_refs(used)=t
                call editor%axis_mode%addItem(construction_target_label(editor%catalog,t))
            end associate
        end do
        editor%axis_refs=editor%axis_refs(:used)
        editor%frame_axis_first=editor%axis_mode%count()
        do i=1,3
            call editor%axis_mode%addItem('Frame '//axes(i:i))
        end do
        editor%direction_caption=QLabel('Direction',editor%dialog)
        if(editor%operation==sweep_operation)call editor%direction_caption%setText('Reference')
        call form%addWidget(editor%direction_caption,row,0)
        call form%addWidget(editor%axis_mode,row,1)
    end subroutine

    subroutine update_fields(data)
        class(*),intent(inout),optional :: data
        integer :: i,id,previous,group
        select type(editor=>data)
        type is(construction_editor)
            if(editor%updating)return
            call update_placement(editor)
            select case(editor%operation)
            case(sweep_operation)
                do i=1,3
                    call editor%attachment(i)%setEnabled(editor%custom_attachment%isChecked())
                end do
                call editor%tolerance%setVisible(editor%sweep_mode%currentIndex()>0)
                call editor%tolerance_caption%setVisible(editor%sweep_mode%currentIndex()>0)
                call editor%axis_mode%setVisible(editor%sweep_mode%currentIndex()==2)
                call editor%direction_caption%setVisible(editor%sweep_mode%currentIndex()==2)
                call editor%reference_values%setVisible(editor%sweep_mode%currentIndex()==2.and.editor%axis_mode%currentIndex()==0)
                call editor%reference_caption%setVisible(editor%sweep_mode%currentIndex()==2.and.editor%axis_mode%currentIndex()==0)
            case(extrude_operation,revolve_operation)
                do i=1,3
                    call editor%vector(i)%setEnabled(editor%axis_mode%currentIndex()==0)
                    if(editor%operation==revolve_operation)call editor%axis_point(i)%setEnabled(editor%axis_mode%currentIndex()==0.or. &
                        editor%axis_mode%currentIndex()>=editor%frame_axis_first)
                end do
                if(editor%operation/=extrude_operation)return
                call editor%distance%setEnabled(editor%axis_mode%currentIndex()>0)
                previous=0
                i=editor%assembly%currentIndex()+1
                if(allocated(editor%assembly_ids))then
                    if(i>=1.and.i<=size(editor%assembly_ids))previous=editor%assembly_ids(i)
                end if
                call editor%assembly%clear()
                call editor%assembly%addItem('New volume or surface')
                editor%assembly_ids=[0]
                id=picked_id(editor%source,editor%source_ids)
                if(associated(editor%document).and.id>0)then
                    associate(t=>editor%sources(id))
                        if(t%rank==3.and.t%feature==pick_face)then
                            do group=1,count_multipatches(editor%document%multipatches)
                                if(.not.multipatch_contains(editor%document%multipatches,group,3,t%id))cycle
                                call editor%assembly%addItem('Extend '//editor%document%multipatches%groups(group)%definition%name)
                                editor%assembly_ids=[editor%assembly_ids,group]
                            end do
                        end if
                    end associate
                end if
                call editor%assembly%setCurrentIndex(max(0,findloc(editor%assembly_ids,previous,dim=1)-1))
                call editor%assembly%setEnabled(size(editor%assembly_ids)>1)
            case default
                return
            end select
        end select
    end subroutine update_fields

    subroutine selected_axis(editor,profile,origin,direction,error)
        type(construction_editor),intent(in) :: editor
        integer,intent(in) :: profile
        real(rk),intent(out) :: origin(3),direction(3)
        character(:),allocatable,intent(out) :: error
        integer :: index
        index=editor%axis_mode%currentIndex()
        origin=0.0_rk
        if(index>=editor%frame_axis_first)then
            direction=editor%frame%axes(:,index-editor%frame_axis_first+1)
            origin=editor%frame%origin
            error=''
            return
        end if
        if(editor%operation==extrude_operation)then
            if(index==1)then
                call construction_normal(editor%sources(profile),direction,error,editor%catalog)
                if(len(error)==0.and.editor%place_xy%isChecked())direction=editor%frame%vector_to_world(direction)
                return
            end if
            index=index-1
        end if
        if(editor%has_point_pair)then
            if(index==1)then
                call construction_axis(editor%axis_refs(:2),origin,direction,error,editor%catalog)
                return
            end if
            index=index+1
        end if
        call construction_axis(editor%axis_refs(index:index),origin,direction,error,editor%catalog)
    end subroutine selected_axis

    integer function picked_id(picker,ids) result(id)
        type(QComboBox),intent(in) :: picker
        integer,intent(in) :: ids(:)
        integer :: row

        row=picker%currentIndex()+1
        id=0
        if(row>=1.and.row<=size(ids))id=ids(row)
    end function picked_id

    subroutine load_profile_kind(editor,kind,preferred)
        type(construction_editor),intent(inout) :: editor
        integer,intent(in) :: kind,preferred
        integer :: i
        logical :: has_profile,has_path

        if(kind==editor%profile_kind)return
        editor%profile_kind=kind
        editor%updating=.true.
        call editor%kinds(kind)%setChecked(.true.)
        call fill_patch_picker(editor,editor%source,kind,preferred,editor%source_ids,editor%sources)
        editor%xy_by_source=editor%source_ids*0-1
        call publish_window_status(editor%dialog,'',blocking=.true.)
        if(kind==1)then
            call editor%result_label%setText('Surface result')
        else
            call editor%result_label%setText('Volume result')
        end if
        select case(editor%operation)
        case(loft_operation)
            editor%orientation_by_source=editor%source_ids*0
            if(allocated(editor%parameter_by_source))deallocate(editor%parameter_by_source)
            allocate(editor%parameter_by_source(size(editor%source_ids)))
            editor%parameter_by_source=''
            call editor%orientation%clear()
            if(kind==1)then
                call editor%orientation%addItem('Forward')
                call editor%orientation%addItem('Reverse')
            else
                do i=1,size(map_labels)
                    call editor%orientation%addItem(trim(map_labels(i)))
                end do
            end if
            editor%section_ids=[integer::]
            call refresh_sections(editor,-1)
        case(sweep_operation)
            has_profile=size(editor%source_ids)>0
            has_path=size(editor%spine_ids)>0
            call editor%apply%setEnabled(has_profile.and.has_path)
            if(.not.editor%preview%isNull())call editor%preview%setEnabled(has_profile.and.has_path)
            if(.not.has_profile.and..not.has_path)then
                call show_error(editor,'Add a profile and a curve to use as the sweep path.')
            else if(.not.has_path)then
                call show_error(editor,'Add a curve to use as the sweep path.')
            else if(.not.has_profile)then
                call show_error(editor,'Add a profile of the selected type or choose another input type.')
            end if
        case default
            call editor%apply%setEnabled(size(editor%source_ids)>0)
            if(.not.editor%preview%isNull())call editor%preview%setEnabled(size(editor%source_ids)>0)
            if(size(editor%source_ids)==0)call show_error(editor,'Add a profile of the selected type or choose another input type.')
        end select
        editor%updating=.false.
        call update_fields(editor)
    end subroutine load_profile_kind

    subroutine refresh_sections(editor,row)
        type(construction_editor),intent(inout) :: editor
        integer,intent(in) :: row
        integer :: i,id,n
        type(QTableWidgetItem) :: item
        logical :: custom,was_updating
        character(:),allocatable :: value
        custom=editor%spacing%currentIndex()==1
        n=size(editor%section_ids)
        was_updating=editor%updating
        editor%updating=.true.
        call editor%sections%setRowCount(n)
        do i=1,n
            id=editor%section_ids(i)
            item=QTableWidgetItem(construction_target_label(editor%catalog,editor%sources(id)))
            call item%setFlags(ior(Qt_ItemIsSelectable,Qt_ItemIsEnabled))
            call editor%sections%setItem(i-1,0,item)
            value=number_text(real(i-1,rk)/max(1,n-1))
            if(custom.and.len_trim(editor%parameter_by_source(id))>0)value=trim(editor%parameter_by_source(id))
            item=QTableWidgetItem(value)
            call item%setFlags(ior(ior(Qt_ItemIsSelectable,Qt_ItemIsEnabled),merge(Qt_ItemIsEditable,0,custom)))
            call editor%sections%setItem(i-1,1,item)
        end do
        if(row>=0.and.row<n)call editor%sections%setCurrentCell(row,0)
        editor%updating=was_updating
        call editor%degree%setRange(0,max(0,size(editor%section_ids)-1))
        call update_section_tools(editor)
        call update_placement(editor)
    end subroutine refresh_sections

    subroutine update_section_tools(editor)
        type(construction_editor),intent(inout) :: editor
        integer :: row,id,n

        id=picked_id(editor%source,editor%source_ids)
        row=editor%sections%currentRow()
        n=size(editor%section_ids)
        call editor%add_section%setEnabled(id>0.and..not.any(editor%section_ids==id))
        call editor%remove_section%setEnabled(row>=0.and.row<n)
        call editor%up%setEnabled(row>0.and.row<n)
        call editor%down%setEnabled(row>=0.and.row<n-1)
        call editor%apply%setEnabled(n>=2)
        if(.not.editor%preview%isNull())call editor%preview%setEnabled(n>=2)
        call editor%orientation%setEnabled(row>=0.and.row<n.and.editor%matched%isChecked())
        if(row>=0.and.row<n)call editor%orientation%setCurrentIndex(editor%orientation_by_source(editor%section_ids(row+1)))
    end subroutine update_section_tools

    function next_name(prefix,catalog) result(name)
        character(*),intent(in) :: prefix
        type(studio_patch_catalog), intent(in), optional :: catalog
        character(:),allocatable :: name
        character(len=20) :: number
        integer :: rank,item,serial

        serial=1
        names: do
            write(number,'(i0)')serial
            name=prefix//' '//trim(number)
            do rank=1,3
                do item=1,single_patch_count(rank,catalog)
                    if(single_patch_name(rank,item,catalog)/=name)cycle
                    serial=serial+1
                    cycle names
                end do
            end do
            return
        end do names
    end function next_name

    subroutine on_kind_changed(kind,data)
        integer,intent(in) :: kind
        class(*),intent(inout),optional :: data

        select type(editor=>data)
        type is(construction_editor)
            call load_profile_kind(editor,kind,0)
        end select
    end subroutine on_kind_changed

    subroutine on_picker_changed(data)
        class(*),intent(inout),optional :: data

        select type(editor=>data)
        type is(construction_editor)
            if(.not.editor%updating)call update_section_tools(editor)
        end select
    end subroutine on_picker_changed

    subroutine on_spacing_changed(data)
        class(*),intent(inout),optional :: data
        select type(editor=>data)
        type is(construction_editor)
            call refresh_sections(editor,editor%sections%currentRow())
        end select
    end subroutine

    subroutine on_section_cell_selected(row,column,last_row,last_column,data)
        integer,intent(in) :: row,column,last_row,last_column
        class(*),intent(inout),optional :: data
        if(row==last_row.and.column==last_column)return
        call on_picker_changed(data)
    end subroutine

    subroutine on_section_cell_changed(row,column,data)
        integer,intent(in) :: row,column
        class(*),intent(inout),optional :: data
        type(QTableWidgetItem) :: item
        select type(editor=>data)
        type is(construction_editor)
            if(editor%updating.or.column/=1.or.editor%spacing%currentIndex()/=1)return
            if(row<0.or.row>=size(editor%section_ids))return
            item=editor%sections%item(row,1)
            editor%parameter_by_source(editor%section_ids(row+1))=item%text()
        end select
    end subroutine

    subroutine update_placement(editor)
        type(construction_editor),intent(inout) :: editor
        type(studio_native_patch) :: patch
        integer,allocatable :: ids(:)
        character(:),allocatable :: error
        logical :: available
        integer :: i,id
        available=.false.
        if(associated(editor%document))then
            if(editor%document%frames%active>0)then
                if(editor%operation==loft_operation)then
                    ids=editor%section_ids
                else
                    ids=[picked_id(editor%source,editor%source_ids)]
                end if
                do i=1,size(ids)
                    id=ids(i)
                    if(id<=0)cycle
                    if(editor%xy_by_source(id)<0)then
                        call resolve_construction_profile(editor%sources(id),patch,error,editor%catalog)
                        editor%xy_by_source(id)=0
                        if(len(error)>0)cycle
                        select type(g=>patch%geometry)
                        type is(nurbs_curve)
                            editor%xy_by_source(id)=merge(1,0,g%in_xy_plane())
                        type is(nurbs_surface)
                            editor%xy_by_source(id)=merge(1,0,g%in_xy_plane())
                        end select
                    end if
                    available=editor%xy_by_source(id)==1
                    if(available)exit
                end do
            end if
        end if
        call editor%place_xy%setVisible(available)
        if(.not.available)call editor%place_xy%setChecked(.false.)
    end subroutine

    subroutine on_orientation_changed(index,data)
        integer,intent(in) :: index
        class(*),intent(inout),optional :: data
        integer :: row
        select type(editor=>data)
        type is(construction_editor)
            if(editor%updating.or.index<0)return
            row=editor%sections%currentRow()+1
            if(row>0.and.row<=size(editor%section_ids))editor%orientation_by_source(editor%section_ids(row))=index
        end select
    end subroutine

    subroutine on_add_section(data)
        class(*),intent(inout),optional :: data
        integer :: id

        select type(editor=>data)
        type is(construction_editor)
            id=picked_id(editor%source,editor%source_ids)
            if(id<=0.or.any(editor%section_ids==id))return
            editor%section_ids=[editor%section_ids,id]
            call publish_window_status(editor%dialog,'',blocking=.true.)
            call refresh_sections(editor,size(editor%section_ids)-1)
        end select
    end subroutine on_add_section

    subroutine on_remove_section(data)
        class(*),intent(inout),optional :: data
        integer :: row,n

        select type(editor=>data)
        type is(construction_editor)
            row=editor%sections%currentRow()+1
            n=size(editor%section_ids)
            if(row<1.or.row>n)return
            editor%section_ids=[editor%section_ids(:row-1),editor%section_ids(row+1:)]
            call publish_window_status(editor%dialog,'',blocking=.true.)
            call refresh_sections(editor,min(row-1,n-2))
        end select
    end subroutine on_remove_section

    subroutine on_move_up(data)
        class(*),intent(inout),optional :: data

        select type(editor=>data)
        type is(construction_editor)
            call move_section(editor,-1)
        end select
    end subroutine on_move_up

    subroutine on_move_down(data)
        class(*),intent(inout),optional :: data

        select type(editor=>data)
        type is(construction_editor)
            call move_section(editor,1)
        end select
    end subroutine on_move_down

    subroutine move_section(editor,step)
        type(construction_editor),intent(inout) :: editor
        integer,intent(in) :: step
        integer :: row,destination,id,n

        row=editor%sections%currentRow()+1
        destination=row+step
        n=size(editor%section_ids)
        if(row<1.or.row>n.or.destination<1.or.destination>n)return
        id=editor%section_ids(row)
        editor%section_ids(row)=editor%section_ids(destination)
        editor%section_ids(destination)=id
        call publish_window_status(editor%dialog,'',blocking=.true.)
        call refresh_sections(editor,destination-1)
    end subroutine move_section

    logical function read_vector(decimal,fields,caption,values,error) result(valid)
        type(QRegularExpressionValidator),intent(in) :: decimal
        type(QLineEdit),intent(inout) :: fields(3)
        character(*),intent(in) :: caption
        real(rk),intent(out) :: values(3)
        character(:),allocatable,intent(out) :: error
        integer :: i

        valid=.false.
        error=''
        do i=1,3
            if(parse_parameter_number(decimal,fields(i)%text(),values(i)))cycle
            error='Enter a finite '//axes(i:i)//' value for the '//caption//'.'
            call fields(i)%setFocus()
            return
        end do
        valid=.true.
    end function read_vector

    subroutine input_changed(data)
        class(*), optional, intent(inout) :: data

        select type(editor=>data)
        type is(construction_editor)
            if(editor%apply%isEnabled())call publish_window_status(editor%dialog,'',blocking=.true.)
        end select
    end subroutine input_changed

    subroutine on_preview(data)
        class(*),intent(inout),optional :: data
        select type(editor=>data)
        type is(construction_editor)
            if(.not.editor%apply%isEnabled())return
            editor%previewing=.true.
            call on_create(editor)
            editor%previewing=.false.
        end select
    end subroutine

    subroutine on_create(data)
        class(*),intent(inout),optional :: data
        type(studio_native_patch),allocatable :: candidate
        type(multipatch_join) :: new_join
        character(:),allocatable :: error,name
        integer :: profile,spine,degree,group,created
        real(rk) :: vector(3),point(3),angle,length
        real(rk),allocatable :: attachment(:),reference(:),tolerance,parameters(:)
        type(coordinate_frame),allocatable :: profile_frame
        integer,allocatable :: loft_degree,orientations(:,:)
        type(QTableWidgetItem) :: parameter_cell
        integer :: section

        select type(editor=>data)
        type is(construction_editor)
            call publish_window_status(editor%dialog,'',blocking=.true.)
            group=0
            if(editor%previewing)allocate(candidate)
            name=editor%name%text()
            profile=picked_id(editor%source,editor%source_ids)
            error=''
            if(editor%place_xy%isChecked())profile_frame=editor%frame
            select case(editor%operation)
            case(extrude_operation,revolve_operation)
                point=0.0_rk
                angle=0.0_rk
                if(editor%axis_mode%currentIndex()==0)then
                    if(.not.read_vector(editor%decimal,editor%vector,'vector',vector,error))then
                        call show_error(editor,error)
                        return
                    end if
                    if(editor%operation==revolve_operation)then
                        if(.not.read_vector(editor%decimal,editor%axis_point,'axis point',point,error))then
                            call show_error(editor,error)
                            return
                        end if
                        point=editor%frame%point_to_world(model_length(point,editor%model_unit,editor%display_unit))
                    else
                        vector=model_length(vector,editor%model_unit,editor%display_unit)
                    end if
                    vector=editor%frame%vector_to_world(vector)
                else
                    call selected_axis(editor,profile,point,vector,error)
                    if(len(error)>0)then
                        call show_error(editor,error)
                        return
                    end if
                    if(editor%operation==revolve_operation.and.editor%axis_mode%currentIndex()>=editor%frame_axis_first)then
                        if(.not.read_vector(editor%decimal,editor%axis_point,'axis point',point,error))then
                            call show_error(editor,error)
                            return
                        end if
                        point=editor%frame%point_to_world(model_length(point,editor%model_unit,editor%display_unit))
                    end if
                    if(editor%operation==extrude_operation)then
                        if(.not.parse_parameter_number(editor%decimal,editor%distance%text(),length))then
                            call show_error(editor,'Enter a finite signed distance.')
                            return
                        end if
                        vector=vector*model_length(length,editor%model_unit,editor%display_unit)
                    end if
                end if
                group=0
                if(editor%operation==extrude_operation)then
                    group=editor%assembly_ids(editor%assembly%currentIndex()+1)
                else if(.not.parse_parameter_number(editor%decimal,editor%angle%text(),angle))then
                    call show_error(editor,'Enter a finite revolution angle in degrees.')
                    return
                end if
                if(group>0.and.allocated(profile_frame))then
                    call show_error(editor,'An assembly extension uses its existing face. Clear profile placement.')
                    return
                end if
                if(group>0)then
                    associate(t=>editor%sources(profile),d=>editor%document)
                        call extend_assembly_face(d%multipatches,group,t%id,t%item,vector,name,created,error,d%patches,d%meshes,candidate,new_join)
                    end associate
                    if(created>0)editor%created_kind=3
                else
                    call publish_selected_construction(editor%operation,editor%sources(profile:profile),name,editor%created_kind,error, &
                        vector=vector,axis_point=point,angle_degrees=angle,catalog=editor%catalog,candidate=candidate,profile_frame=profile_frame)
                end if
            case(sweep_operation)
                spine=picked_id(editor%spine,editor%spine_ids)
                if(editor%custom_attachment%isChecked())then
                    if(.not.read_vector(editor%decimal,editor%attachment,'attachment',point,error))then
                        call show_error(editor,error)
                        return
                    end if
                    attachment=editor%frame%point_to_world(model_length(point,editor%model_unit,editor%display_unit))
                end if
                if(editor%sweep_mode%currentIndex()>0)then
                    if(.not.parse_parameter_number(editor%decimal,editor%tolerance%text(),length))then
                        call show_error(editor,'Enter a positive follow-path tolerance.')
                        return
                    end if
                    tolerance=model_length(length,editor%model_unit,editor%display_unit)
                    if(editor%sweep_mode%currentIndex()==2)then
                        if(editor%axis_mode%currentIndex()==0)then
                            if(.not.read_vector(editor%decimal,editor%reference,'reference vector',vector,error))then
                                call show_error(editor,error)
                                return
                            end if
                            reference=editor%frame%vector_to_world(vector)
                        else
                            call selected_axis(editor,profile,point,vector,error)
                            if(len(error)>0)then
                                call show_error(editor,error)
                                return
                            end if
                            reference=vector
                        end if
                    end if
                end if
                call publish_selected_construction(editor%operation,editor%sources(profile:profile),name,editor%created_kind,error, &
                    spine=editor%paths(spine),catalog=editor%catalog,attachment=attachment,follow_tolerance=tolerance,reference=reference,candidate=candidate,profile_frame=profile_frame)
            case(loft_operation)
                if(editor%spacing%currentIndex()==1)then
                    allocate(parameters(size(editor%section_ids)))
                    do section=1,size(parameters)
                        parameter_cell=editor%sections%item(section-1,1)
                        if(.not.parse_parameter_number(editor%decimal,parameter_cell%text(),parameters(section)))then
                            call show_error(editor,'Enter a finite parameter for section '//integer_text(section)//'.')
                            return
                        end if
                    end do
                end if
                degree=editor%degree%value()
                if(degree>0)loft_degree=degree
                if(editor%matched%isChecked().and.any(editor%orientation_by_source(editor%section_ids)/=0))then
                    allocate(orientations(editor%profile_kind,size(editor%section_ids)))
                    do section=1,size(editor%section_ids)
                        orientations(:,section)=axis_maps(:editor%profile_kind,1+editor%orientation_by_source(editor%section_ids(section)))
                    end do
                end if
                call publish_selected_construction(editor%operation,editor%sources(editor%section_ids),name,editor%created_kind,error, &
                    degree=loft_degree,catalog=editor%catalog,match_sections=editor%matched%isChecked(),orientations=orientations,parameters=parameters,candidate=candidate,profile_frame=profile_frame)
            case default
                call show_error(editor,'Unknown construction operation.')
                return
            end select
            if(allocated(candidate).and.len(error)==0)then
                section=0
                if(allocated(editor%section_ids))section=size(editor%section_ids)
                call prepare_single_draft(editor%draft,candidate,name,group,new_join,error, &
                    section_preview(construction_actions(editor%operation),section,parameters))
                if(allocated(editor%draft))then
                    call editor%dialog%accept()
                    return
                end if
            end if
            if(editor%created_kind>0.and.len(error)==0)then
                call editor%dialog%accept()
            else
                call show_error(editor,error)
            end if
        end select
    end subroutine on_create

    subroutine show_error(editor,error)
        type(construction_editor),intent(inout) :: editor
        character(*),intent(in) :: error

        call publish_window_status(editor%dialog,error,warning=.true.,blocking=.true.)
    end subroutine show_error

    subroutine on_cancel(data)
        class(*),intent(inout),optional :: data
        select type(editor=>data)
        type is(construction_editor)
            call editor%dialog%reject()
        end select
    end subroutine on_cancel
end module studio_construction_dialog
