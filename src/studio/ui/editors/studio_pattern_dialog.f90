module studio_pattern_dialog
    use qt, only: QWidget,QDialog,QDialog_Accepted,QDialogButtonBox,QDialogButtonBox_AcceptRole,QDialogButtonBox_Cancel, &
        QComboBox,QSpinBox,QLineEdit,QRegularExpressionValidator,QLabel,QPushButton,QGridLayout,QHBoxLayout,QCheckBox,Qt_PlainText
    use forcad, only: rk,coordinate_frame,geometry_pattern,mirror_copy,linear_pattern,circular_pattern,pattern_step,pattern_extent,pattern_full
    use studio_patterns, only: pattern_names,prepare_pattern_draft
    use studio_construction, only: profile_dimension,resolve_pattern_reference,selected_pattern_sources
    use studio_construction_draft, only: construction_draft
    use studio_construction_dialog, only: construction_target_label
    use studio_single_patch, only: read_patch_inspection,patch_inspection
    use studio_document, only: studio_document_t
    use studio_multipatch_collection, only: count_multipatches
    use studio_selection, only: selection_set_t,selection_target_t,selection_patch,selection_assembly, &
        pick_vertex,pick_edge,pick_face
    use studio_parameter_editor, only: parameter_number_pattern,parse_parameter_number
    use studio_units, only: length_caption,model_length
    use studio_presentation_text, only: integer_text
    use studio_status_hints, only: publish_window_status
    use studio_theme, only: studio_style_primary
    implicit none(type,external)
    private
    public :: edit_geometry_pattern
    character(3),parameter :: xyz='XYZ'
    type :: pattern_editor
        type(studio_document_t),pointer :: document=>null()
        type(construction_draft),allocatable :: draft
        type(selection_target_t),allocatable :: picks(:),sources(:)
        integer,allocatable :: shapes(:),points(:)
        integer :: mode=0,npoints=0,display_unit=0,point_choice=-1
        type(QDialog) :: dialog
        type(QComboBox) :: frame,reference,spacing,point_ids(3)
        type(QLabel) :: source_label,direction_label,origin_label,distance_label,angle_label,point_label,frame_label
        type(QWidget) :: direction_row,origin_row,point_row
        type(QLineEdit) :: direction(3),origin(3),distance,angle
        type(QCheckBox) :: reverse
        type(QSpinBox) :: copies
        type(QRegularExpressionValidator) :: decimal
    end type
contains
    subroutine edit_geometry_pattern(parent,document,selection,mode,display_unit,draft,error)
        class(QWidget),intent(in) :: parent
        type(studio_document_t),target,intent(inout) :: document
        type(selection_set_t),intent(in) :: selection
        integer,intent(in) :: mode,display_unit
        type(construction_draft),allocatable,intent(out) :: draft
        character(:),allocatable,intent(out) :: error
        type(pattern_editor),target :: e
        type(QGridLayout) :: grid
        type(QHBoxLayout) :: point_layout
        type(QDialogButtonBox) :: buttons
        type(QPushButton) :: preview
        type(patch_inspection) :: data
        integer :: i,j,ref,initial,npoints,nshapes
        character(2),parameter :: plane(3)=['YZ','ZX','XY']
        character(:),allocatable :: title
        logical :: is_point
        error='Select the patches or assemblies to copy. You may also pick reference geometry.'
        if(mode<mirror_copy.or.mode>circular_pattern.or.selection%count()==0)return
        e%picks=selection%items
        if(any(e%picks%category/=selection_patch.and.e%picks%category/=selection_assembly))return
        e%document=>document
        e%display_unit=display_unit
        e%mode=mode
        e%npoints=merge(3,2,mode==mirror_copy)
        e%dialog=QDialog(parent)
        call e%dialog%setWindowTitle(trim(pattern_names(mode)))
        call e%dialog%setObjectName('studioPatternDialog')
        grid=QGridLayout(e%dialog)
        call grid%setContentsMargins(14,12,14,12)
        call grid%setSpacing(6)
        e%decimal=QRegularExpressionValidator(parameter_number_pattern,e%dialog)
        e%source_label=QLabel('',e%dialog)
        call e%source_label%setTextFormat(Qt_PlainText)
        call e%source_label%setObjectName('studioPatternSources')
        call grid%addWidget(e%source_label,0,0,1,2)
        e%frame=QComboBox(e%dialog)
        call e%frame%setObjectName('studioPatternFrame')
        call e%frame%setAccessibleName('Coordinate frame')
        do i=0,document%frames%count()
            call e%frame%addItem(document%frames%name_at(i))
        end do
        call e%frame%setCurrentIndex(document%frames%active)
        e%frame_label=QLabel('Frame',e%dialog)
        call grid%addWidget(e%frame_label,1,0)
        call grid%addWidget(e%frame,1,1)
        e%reference=QComboBox(e%dialog)
        call e%reference%setObjectName('studioPatternReference')
        call e%reference%setAccessibleName('Placement reference')
        call e%reference%addItem('Enter coordinates')
        do i=1,3
            if(mode==mirror_copy)then
                call e%reference%addItem('Frame '//plane(i)//' plane')
            else
                call e%reference%addItem('Frame '//xyz(i:i)//' axis')
            end if
        end do
        allocate(e%shapes(size(e%picks)),e%points(size(e%picks)))
        npoints=0
        nshapes=0
        initial=0
        do i=1,size(e%picks)
            associate(t=>e%picks(i))
                if(t%category/=selection_patch)cycle
                is_point=t%feature==pick_vertex
                if(t%rank==1.and.t%feature==0)then
                    call read_patch_inspection(1,t%id,document%patches,data,0,0,0,0)
                    is_point=data%valid.and.data%control_count==1
                end if
                if(is_point)then
                    npoints=npoints+1
                    e%points(npoints)=i
                    cycle
                end if
                if(profile_dimension(t)/=merge(2,1,mode==mirror_copy))cycle
                nshapes=nshapes+1
                e%shapes(nshapes)=i
                call e%reference%addItem(construction_target_label(document%patches,t))
                if(initial==0.and.(t%feature==pick_face.or.t%feature==pick_edge))initial=3+nshapes
            end associate
        end do
        if(npoints>=e%npoints)then
            e%point_choice=4+nshapes
            call e%reference%addItem(trim(merge('Three picked points','Two picked points  ',mode==mirror_copy)))
            if(initial==0)initial=e%point_choice
        end if
        call grid%addWidget(QLabel(trim(merge('Mirror plane','Direction   ',mode==mirror_copy)),e%dialog),2,0)
        call grid%addWidget(e%reference,2,1)
        e%point_label=QLabel('Points',e%dialog)
        e%point_row=QWidget(e%dialog)
        point_layout=QHBoxLayout(e%point_row)
        call point_layout%setContentsMargins(0,0,0,0)
        do i=1,e%npoints
            e%point_ids(i)=QComboBox(e%point_row)
            call e%point_ids(i)%setAccessibleName('Reference point '//integer_text(i))
            call e%point_ids(i)%setObjectName('studioPatternPoint'//integer_text(i))
            do j=1,npoints
                ref=e%points(j)
                call e%point_ids(i)%addItem(construction_target_label(document%patches,e%picks(ref)))
            end do
            if(i<=npoints)call e%point_ids(i)%setCurrentIndex(i-1)
            call point_layout%addWidget(e%point_ids(i))
        end do
        call grid%addWidget(e%point_label,3,0)
        call grid%addWidget(e%point_row,3,1)
        select case(mode)
        case(mirror_copy)
            title='Plane normal'
        case(linear_pattern)
            title=length_caption('Displacement',display_unit)
        case default
            title='Axis direction'
        end select
        e%direction_label=QLabel(title,e%dialog)
        e%direction_row=coordinate_row(e%dialog,e%direction,'Direction',title)
        call e%direction(1)%setText('1')
        call grid%addWidget(e%direction_label,4,0)
        call grid%addWidget(e%direction_row,4,1)
        title=length_caption('Through point',display_unit)
        e%origin_label=QLabel(title,e%dialog)
        e%origin_row=coordinate_row(e%dialog,e%origin,'Origin',title)
        call grid%addWidget(e%origin_label,5,0)
        call grid%addWidget(e%origin_row,5,1)
        if(mode/=mirror_copy)then
            e%copies=QSpinBox(e%dialog)
            call e%copies%setRange(1,huge(1)-1)
            call e%copies%setValue(1)
            call e%copies%setObjectName('studioPatternCopies')
            call e%copies%setAccessibleName('Additional copies')
            call grid%addWidget(QLabel('Additional copies',e%dialog),6,0)
            call grid%addWidget(e%copies,6,1)
            e%spacing=QComboBox(e%dialog)
            call e%spacing%setObjectName('studioPatternSpacing')
            call e%spacing%setAccessibleName('Pattern spacing')
            call e%spacing%addItem('Step between copies')
            call e%spacing%addItem('Total extent')
            if(mode==circular_pattern)call e%spacing%addItem('Full circle')
            call grid%addWidget(QLabel('Spacing',e%dialog),7,0)
            call grid%addWidget(e%spacing,7,1)
        end if
        e%distance_label=QLabel('',e%dialog)
        e%distance=number_field(e%dialog,'Distance','Pattern distance','1')
        call grid%addWidget(e%distance_label,8,0)
        call grid%addWidget(e%distance,8,1)
        e%angle_label=QLabel('',e%dialog)
        e%angle=number_field(e%dialog,'Angle','Pattern angle in degrees','45')
        call grid%addWidget(e%angle_label,9,0)
        call grid%addWidget(e%angle,9,1)
        e%reverse=QCheckBox('Reverse rotation',e%dialog)
        call e%reverse%setObjectName('studioPatternReverse')
        call grid%addWidget(e%reverse,10,1)
        buttons=QDialogButtonBox(QDialogButtonBox_Cancel,e%dialog)
        preview=buttons%addButton('Preview',QDialogButtonBox_AcceptRole)
        call preview%setObjectName('studioPatternPreview')
        call studio_style_primary(preview)
        call buttons%accepted%connect(accept_pattern,e)
        call buttons%rejected%connect(cancel_pattern,e)
        call grid%addWidget(buttons,11,0,1,2)
        call e%reference%setCurrentIndex(initial)
        call refresh_editor(initial,e)
        call e%reference%currentIndexChanged%connect(refresh_editor,e)
        if(mode/=mirror_copy)call e%spacing%currentIndexChanged%connect(refresh_editor,e)
        do i=1,e%npoints
            call e%point_ids(i)%currentIndexChanged%connect(refresh_editor,e)
        end do
        if(e%dialog%exec()==QDialog_Accepted)call move_alloc(e%draft,draft)
        call publish_window_status(e%dialog,'',blocking=.true.)
        error=''
        call e%dialog%delete()
    end subroutine

    function number_field(parent,key,caption,value) result(field)
        class(QWidget),intent(in) :: parent
        character(*),intent(in) :: key,caption,value
        type(QLineEdit) :: field
        field=QLineEdit('',parent)
        call field%setObjectName('studioPattern'//key)
        call field%setAccessibleName(caption)
        call field%setText(value)
    end function

    function coordinate_row(parent,fields,key,caption) result(row)
        class(QWidget),intent(in) :: parent
        type(QLineEdit),intent(out) :: fields(3)
        character(*),intent(in) :: key,caption
        type(QWidget) :: row
        type(QHBoxLayout) :: layout
        integer :: i
        row=QWidget(parent)
        layout=QHBoxLayout(row)
        call layout%setContentsMargins(0,0,0,0)
        call layout%setSpacing(4)
        do i=1,3
            fields(i)=number_field(row,key//xyz(i:i),caption//' '//xyz(i:i),'0')
            call layout%addWidget(QLabel(xyz(i:i),row))
            call layout%addWidget(fields(i),1)
        end do
    end function

    function reference_indices(e) result(refs)
        type(pattern_editor),intent(in) :: e
        integer,allocatable :: refs(:)
        integer :: i,choice
        choice=e%reference%currentIndex()
        allocate(refs(0))
        if(choice<4)return
        if(choice==e%point_choice)then
            refs=[(e%points(e%point_ids(i)%currentIndex()+1),i=1,e%npoints)]
        else
            refs=[e%shapes(choice-3)]
        end if
    end function

    subroutine refresh_editor(index,data)
        integer,intent(in) :: index
        class(*),optional,intent(inout) :: data
        type(selection_set_t) :: sources
        type(selection_target_t) :: source
        integer,allocatable :: refs(:)
        integer :: choice,spacing
        logical :: from_points,full,use_distance
        character(:),allocatable :: title
        select type(e=>data)
        type is(pattern_editor)
            if(index<0)return
            choice=e%reference%currentIndex()
            refs=reference_indices(e)
            from_points=choice==e%point_choice.and.choice>=4
            spacing=0
            if(e%mode/=mirror_copy)spacing=e%spacing%currentIndex()
            full=spacing==2
            use_distance=e%mode==linear_pattern.and.choice/=0
            call e%point_label%setVisible(from_points)
            call e%point_row%setVisible(from_points)
            call e%direction_label%setVisible(choice==0)
            call e%direction_row%setVisible(choice==0)
            call e%origin_label%setVisible(choice==0.and.e%mode/=linear_pattern)
            call e%origin_row%setVisible(choice==0.and.e%mode/=linear_pattern)
            call e%frame%setEnabled(choice<4)
            call e%frame_label%setEnabled(choice<4)
            call e%distance_label%setVisible(use_distance)
            call e%distance%setVisible(use_distance)
            call e%angle_label%setVisible(e%mode==circular_pattern.and..not.full)
            call e%angle%setVisible(e%mode==circular_pattern.and..not.full)
            call e%reverse%setVisible(full)
            call e%distance_label%setText(length_caption(trim(merge('Total distance','Step distance ',spacing==1)),e%display_unit))
            call e%angle_label%setText(trim(merge('Total angle','Step angle ',spacing==1))//' (°)')
            if(e%mode==linear_pattern)call e%direction_label%setText(length_caption(trim(merge('Total displacement','Step displacement ',spacing==1)),e%display_unit))
            call selected_pattern_sources(e%picks,e%picks(refs),sources,use_reference_parent=.true.)
            call move_alloc(sources%items,e%sources)
            title=integer_text(size(e%sources))//' source objects'
            if(size(e%sources)==1)then
                source=e%sources(1)
                if(source%category==selection_patch)then
                    title=e%document%patches%patch_name(source%rank,source%id)
                else if(source%id>=1.and.source%id<=count_multipatches(e%document%multipatches))then
                    title=e%document%multipatches%groups(source%id)%definition%name
                end if
            end if
            call e%source_label%setText(title)
        end select
    end subroutine

    subroutine read_pattern(e,pattern,error)
        type(pattern_editor),intent(in) :: e
        type(geometry_pattern),intent(out) :: pattern
        character(:),allocatable,intent(out) :: error
        type(coordinate_frame) :: frame
        integer,allocatable :: refs(:)
        real(rk) :: values(3),distance
        integer :: frame_id,i,choice
        pattern%mode=e%mode
        choice=e%reference%currentIndex()
        frame_id=e%frame%currentIndex()
        if(frame_id>0)frame=e%document%frames%entries(frame_id)%placement
        if(e%mode/=mirror_copy)then
            pattern%copies=e%copies%value()
            select case(e%spacing%currentIndex())
            case(0)
                pattern%spacing=pattern_step
            case(1)
                pattern%spacing=pattern_extent
            case(2)
                pattern%spacing=pattern_full
            case default
                error='Choose a spacing mode.'
                return
            end select
        end if
        error='Select at least one source object in addition to the reference geometry.'
        if(size(e%sources)==0)return
        select case(choice)
        case(0)
            error='Enter three finite direction components in the chosen frame.'
            do i=1,3
                if(.not.parse_parameter_number(e%decimal,e%direction(i)%text(),values(i)))return
            end do
            if(e%mode==linear_pattern)values=model_length(values,e%document%model_unit,e%display_unit)
            pattern%direction=frame%vector_to_world(values)
            if(e%mode/=linear_pattern)then
                error='Enter a finite through point in the chosen frame.'
                do i=1,3
                    if(.not.parse_parameter_number(e%decimal,e%origin(i)%text(),values(i)))return
                end do
                pattern%origin=frame%point_to_world(model_length(values,e%document%model_unit,e%display_unit))
            end if
        case(1:3)
            pattern%origin=frame%origin
            pattern%direction=frame%axes(:,choice)
        case default
            refs=reference_indices(e)
            call resolve_pattern_reference(e%document%patches,e%mode==mirror_copy,e%picks(refs),pattern%origin,pattern%direction,error)
            if(len(error)>0)return
        end select
        if(choice/=0.and.e%mode==linear_pattern)then
            error='Enter a finite signed pattern distance.'
            if(.not.parse_parameter_number(e%decimal,e%distance%text(),distance))return
            pattern%direction=pattern%direction*model_length(distance,e%document%model_unit,e%display_unit)
        end if
        if(e%mode==circular_pattern)then
            if(pattern%spacing==pattern_full)then
                pattern%angle=merge(-360.0_rk,360.0_rk,e%reverse%isChecked())
            else
                error='Enter a finite signed angle in degrees.'
                if(.not.parse_parameter_number(e%decimal,e%angle%text(),pattern%angle))return
            end if
        end if
        error=''
    end subroutine

    subroutine accept_pattern(data)
        class(*),optional,intent(inout) :: data
        type(geometry_pattern) :: pattern
        character(:),allocatable :: error
        select type(e=>data)
        type is(pattern_editor)
            call read_pattern(e,pattern,error)
            if(len(error)==0)call prepare_pattern_draft(e%document,e%sources,pattern,e%draft,error)
            if(len(error)>0)then
                call publish_window_status(e%dialog,error,warning=.true.,blocking=.true.)
            else
                call e%dialog%accept()
            end if
        end select
    end subroutine

    subroutine cancel_pattern(data)
        class(*),optional,intent(inout) :: data
        select type(e=>data)
        type is(pattern_editor)
            call e%dialog%reject()
        end select
    end subroutine
end module studio_pattern_dialog
