module forcad_studio_measure_dialog
    use forcad_render, only: camera_t => camera
    use forcad_studio_theme, only: dialog_layout
    use, intrinsic :: iso_c_binding, only: dp=>c_double
    use forcad_core, only: frame_t => frame
    use fordebug, only: debug
    use qt, only: QComboBox, QPushButton, QRegularExpressionValidator, QCheckBox, QDialog, QDialogButtonBox, &
        QDialogButtonBox_Close, QFrame, QFrame_HLine, QHBoxLayout, QLabel, QLineEdit, QVBoxLayout, Qt_PlainText, QWidget
    use forcad_studio_edit_history, only: document_undo_stamp
    use forcad_studio_parameter_editor, only: parse_parameter_number, parameter_number_pattern
    use forcad_studio_selection, only: selection_target_t, selection_patch, pick_face, pick_edge
    use forcad_studio_patch, only: patch_projection
    use forcad_studio_units, only: unitless,display_length,length_caption
    use forcad_studio_document, only: studio_document_t
    use forcad_studio_labels, only: number_text,integer_text,compact_scalar
    use forcad_studio_measurements, only: measurement_t, measurement_annotation, measurement_label, measurement_unit, measurement_warning, &
        vertex_pair, measure_vertices, closest_in_frame
    implicit none(type, external)
    private
    public :: show_geometry_measure, paint_measurement_annotation

    type :: projection_editor
        type(studio_document_t),pointer :: document=>null()
        type(frame_t) :: frame
        type(selection_target_t) :: target
        type(QLineEdit) :: xyz(3)
        type(QComboBox) :: mode
        type(QRegularExpressionValidator) :: decimal
        type(QLabel) :: result
        integer :: unit
    end type
contains
    subroutine show_geometry_measure(parent,document,measures,name,targets,annotation)
        class(QWidget), intent(in) :: parent
        type(studio_document_t), intent(inout),target :: document
        type(selection_target_t),intent(in),optional :: targets(:)
        type(measurement_annotation),intent(inout),optional :: annotation
        type(measurement_annotation) :: pending
        type(QCheckBox) :: pin
        character(:),allocatable :: caption
        type(projection_editor),target :: editor
        real(dp) :: delta(3),distance
        integer :: unit
        type(measurement_t), intent(in) :: measures(3)
        character(*), intent(in) :: name
        type(QDialog), target :: dialog
        type(QDialogButtonBox) :: buttons
        type(QVBoxLayout) :: layout
        type(QHBoxLayout) :: row
        type(QLabel) :: heading, readout
        type(QLineEdit) :: value
        type(QFrame) :: separator
        character(:), allocatable :: result,warning,units
        integer :: dismissed,kind,rows

        dialog=QDialog(parent)
        call dialog%setObjectName('studioMeasureDialog')
        call dialog%setWindowTitle('Measurements')
        call dialog%setMinimumWidth(336)
        layout=QVBoxLayout(dialog)
        call dialog_layout(layout)
        if(name/='')then
            heading=QLabel(name,dialog)
            call heading%setObjectName('studioDialogTitle')
            call heading%setTextFormat(Qt_PlainText)
            call heading%setWordWrap(.true.)
            call layout%addWidget(heading)
        end if
        rows=0
        do kind=1,3
            associate(measure=>measures(kind))
                if(measure%count==0)cycle
                if(rows>0)then
                    separator=QFrame(dialog)
                    call separator%setFrameShape(QFrame_HLine)
                    call layout%addWidget(separator)
                end if
                rows=rows+1
                if(measure%diagnostic%has_error())then
                    readout=QLabel(measurement_label(kind)//' unavailable. '//trim(measure%diagnostic%get_message()),dialog)
                    call readout%setTextFormat(Qt_PlainText)
                    call readout%setWordWrap(.true.)
                    call readout%setProperty('dialogRole','error')
                    call layout%addWidget(readout)
                    cycle
                end if
                row=QHBoxLayout()
                readout=QLabel(measurement_label(kind),dialog)
                call row%addWidget(readout)
                result=number_text(measure%value)
                units=measurement_unit(document,kind)
                if(len(units)>0)result=result//' '//units
                if(measure%positioned)then
                    caption=trim(measurement_label(kind)//'  '//compact_scalar(measure%value)//' '//units)
                    pending%points(:,1)=measure%anchor
                    pending%points(:,2)=measure%anchor
                end if
                value=QLineEdit(result,dialog)
                call value%setObjectName('studioMeasureResult')
                call value%setAccessibleName(measurement_label(kind))
                call value%setReadOnly(.true.)
                call value%setProperty('cursorPosition',0)
                call row%addWidget(value,1)
                call layout%addLayout(row)
                warning=measurement_warning(measure)
                if(len(warning)==0)cycle
                readout=QLabel(warning,dialog)
                call readout%setObjectName('studioMeasureNote')
                call readout%setTextFormat(Qt_PlainText)
                call readout%setWordWrap(.true.)
                call readout%setProperty('dialogRole','detail')
                if(measure%diagnostic%has_warning())call readout%setStyleSheet('color:#f4ce8b;')
                call layout%addWidget(readout)
            end associate
        end do
        unit=document%display_unit
        if(unit==unitless)unit=document%model_unit
        if(present(targets))then
            if(vertex_pair(targets))then
                call measure_vertices(document,targets,document%frames%current(),unit,delta,distance,result,pending%points)
                if(len(result)==0)then
                    result=length_caption(document%frames%name_at(document%frames%active),unit)//new_line('a')// &
                        'Distance   '//compact_scalar(distance)//new_line('a')//'ΔX, ΔY, ΔZ   '//format_vector(delta)
                    caption=trim('Distance  '//compact_scalar(distance)//' '//measurement_unit(document,1))
                    pending%distance=.true.
                end if
                readout=QLabel(result,dialog)
                call readout%setObjectName('studioVertexDistance')
                call readout%setTextFormat(Qt_PlainText)
                call readout%setWordWrap(.true.)
                call layout%addWidget(readout)
                rows=rows+1
            else if(size(targets)==1)then
                if(targets(1)%category==selection_patch)then
                    editor%document=>document
                    editor%target=targets(1)
                    editor%unit=unit
                    editor%frame=document%frames%current()
                    call add_projection_editor(dialog,layout,editor)
                    rows=rows+1
                end if
            end if
        end if
        if(rows==0)then
            readout=QLabel('Select geometry to measure, or pick two vertices in order for distance.',dialog)
            call readout%setWordWrap(.true.)
            call readout%setProperty('dialogRole','detail')
            call layout%addWidget(readout)
        end if
        buttons=QDialogButtonBox(QDialogButtonBox_Close,dialog)
        call buttons%rejected%connect(close_measure,dialog)
        row=QHBoxLayout()
        if(present(annotation).and.present(targets).and.allocated(caption))then
            pending%unit=document%display_unit
            pending%revision=document%document_revision
            pending%stamp=document_undo_stamp(document)
            pending%targets=targets
            pin=QCheckBox('Show on model',dialog)
            call pin%setObjectName('studioShowMeasurement')
            call pin%setChecked(annotation%matches(document,targets))
            call row%addWidget(pin)
        end if
        call row%addStretch()
        call row%addWidget(buttons)
        call layout%addLayout(row)
        dismissed=dialog%exec()
        if(present(annotation))then
            annotation=measurement_annotation()
            if(allocated(pending%targets))then
                if(pin%isChecked())then
                    pending%text=caption
                    annotation=pending
                end if
            end if
        end if
        call dialog%delete()
    end subroutine show_geometry_measure

    subroutine paint_measurement_annotation(painter,s,camera,annotation)
        use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
        use qt, only: QPainter, QFont, QPen, QColor, Qt_AlignCenter
        use forcad_studio_state, only: studio_t
        use forcad_studio_viewport_camera, only: workspace_view_bounds
        use forcad_studio_viewport_shapes, only: draw_dot
        type(QPainter),intent(inout) :: painter
        type(studio_t),intent(in) :: s
        type(camera_t),intent(in) :: camera
        type(measurement_annotation),intent(in) :: annotation
        real(dp) :: first(3),last(3),center(2),bounds(4),x,y,width,height

        if(.not.allocated(annotation%text))return
        first=camera%project(annotation%points(:,1))
        last=camera%project(annotation%points(:,2))
        center=0.5_dp*first(:2)+0.5_dp*last(:2)
        if(.not.all(ieee_is_finite(center)))return
        bounds=workspace_view_bounds(s)
        if(any(center<bounds(:2)).or.any(center>bounds(3:)))return
        call painter%save()
        call painter%setFont(QFont(family='Noto Sans',pointSize=9.0_dp,bold=.true.))
        width=real(painter%textWidth(annotation%text),dp)+18
        height=real(painter%fontHeight(),dp)+8
        if(width<=bounds(3)-bounds(1)-8.and.height<=bounds(4)-bounds(2)-8)then
            x=center(1)+22
            if(x+width>bounds(3)-4)x=center(1)-width-22
            x=max(bounds(1)+4,min(x,bounds(3)-width-4))
            y=center(2)-height-28
            if(y<bounds(2)+4)y=center(2)+28
            y=max(bounds(2)+4,min(y,bounds(4)-height-4))
            call painter%setPen(QPen(QColor('#76d8d4'),1.4_dp))
            call painter%setBrush(QColor('#15333e'))
            call painter%drawLine(center(1),center(2),x+width/2,y+height/2)
            if(annotation%distance)then
                call painter%drawLine(first(1),first(2),last(1),last(2))
                call draw_dot(painter,last(:2),4.0_dp)
            end if
            call draw_dot(painter,first(:2),4.0_dp)
            call painter%drawRect(x,y,width,height)
            call painter%setPen(QColor('#e5fcfa'))
            call painter%drawText(x,y,width,height,Qt_AlignCenter,annotation%text)
        end if
        call painter%restore()
    end subroutine paint_measurement_annotation

    function format_vector(values) result(text)
        real(dp),intent(in) :: values(:)
        character(:),allocatable :: text
        integer :: i
        text=compact_scalar(values(1))
        do i=2,size(values)
            text=text//', '//compact_scalar(values(i))
        end do
    end function

    subroutine add_projection_editor(dialog,layout,editor)
        type(QDialog),intent(inout) :: dialog
        type(QVBoxLayout),intent(inout) :: layout
        type(projection_editor),intent(inout),target :: editor
        type(QHBoxLayout) :: row
        type(QLabel) :: label
        type(QPushButton) :: search
        type(QFrame) :: separator
        character(*),parameter :: xyz='XYZ'
        character(16),parameter :: modes(*)=[character(16)::'Exterior','Include interior','Face 1 · U min','Face 2 · U max', &
            'Face 3 · V min','Face 4 · V max','Face 5 · W min','Face 6 · W max']
        integer :: i
        separator=QFrame(dialog)
        call separator%setFrameShape(QFrame_HLine)
        call layout%addWidget(separator)
        label=QLabel('Closest point · '//length_caption(editor%document%frames%name_at(editor%document%frames%active),editor%unit),dialog)
        call label%setTextFormat(Qt_PlainText)
        call layout%addWidget(label)
        editor%decimal=QRegularExpressionValidator(parameter_number_pattern,dialog)
        row=QHBoxLayout()
        do i=1,3
            label=QLabel(xyz(i:i),dialog)
            call row%addWidget(label)
            editor%xyz(i)=QLineEdit('0',dialog)
            call editor%xyz(i)%setObjectName('studioQuery'//xyz(i:i))
            call editor%xyz(i)%setAccessibleName('Query '//xyz(i:i))
            call row%addWidget(editor%xyz(i),1)
        end do
        call layout%addLayout(row)
        row=QHBoxLayout()
        if(editor%target%rank==3.and.editor%target%feature/=pick_edge)then
            editor%mode=QComboBox(dialog)
            call editor%mode%setObjectName('studioProjectionMode')
            call editor%mode%setAccessibleName('Volume search')
            do i=1,size(modes)
                call editor%mode%addItem(trim(modes(i)))
            end do
            if(editor%target%feature==pick_face)call editor%mode%setCurrentIndex(1+editor%target%item)
            call row%addWidget(editor%mode)
        end if
        search=QPushButton('Find closest point',dialog)
        call search%setObjectName('studioFindClosest')
        call row%addWidget(search)
        call layout%addLayout(row)
        editor%result=QLabel('',dialog)
        call editor%result%setObjectName('studioClosestResult')
        call editor%result%setTextFormat(Qt_PlainText)
        call editor%result%setWordWrap(.true.)
        call layout%addWidget(editor%result)
        call search%clicked%connect(find_closest,editor)
        do i=1,3
            call editor%xyz(i)%textChanged%connect(query_changed,editor)
        end do
        if(editor%target%rank==3.and.editor%target%feature/=pick_edge)call editor%mode%currentIndexChanged%connect(mode_changed,editor)
    end subroutine

    subroutine query_changed(text,data)
        character(*),intent(in) :: text
        class(*),intent(inout),optional :: data
        select type(editor=>data)
        type is(projection_editor)
            if(len_trim(text)==0)then
                call editor%result%setText('Enter X, Y and Z to find the closest point.')
            else
                call editor%result%setText('')
            end if
        end select
    end subroutine

    subroutine mode_changed(index,data)
        integer,intent(in) :: index
        class(*),intent(inout),optional :: data
        select type(editor=>data)
        type is(projection_editor)
            if(index>=0)call editor%result%setText('')
        end select
    end subroutine

    subroutine find_closest(data)
        class(*),intent(inout),optional :: data
        type(patch_projection) :: hit
        type(debug) :: diagnostic
        real(dp) :: query(3),point(3),delta(3)
        integer :: i,mode
        character(:),allocatable :: message
        select type(editor=>data)
        type is(projection_editor)
            do i=1,3
                if(.not.parse_parameter_number(editor%decimal,editor%xyz(i)%text(),query(i)))then
                    call editor%result%setText('Enter a finite number for each coordinate.')
                    return
                end if
            end do
            mode=0
            if(editor%target%rank==3.and.editor%target%feature/=pick_edge)mode=editor%mode%currentIndex()
            call closest_in_frame(editor%document,editor%target%rank,editor%target%id,max(0,mode-1),mode==1,editor%frame, &
                editor%unit,query,hit,point,delta,message,diagnostic,edge=merge(editor%target%item,0,editor%target%feature==pick_edge))
            if(diagnostic%has_error())message=message//' '//trim(diagnostic%get_suggestion())
            if(len(message)==0)then
                message='Closest XYZ   '//format_vector(point)//new_line('a')//'ΔX, ΔY, ΔZ   '//format_vector(delta)//new_line('a')// &
                    'Distance   '//compact_scalar(display_length(hit%distance,editor%document%model_unit,editor%unit))//new_line('a')// &
                    'Patch parameters   '//format_vector(hit%parameters(:editor%target%rank))
                if(hit%face>0)message=message//' · '//'Face '//integer_text(hit%face)
            end if
            call editor%result%setText(message)
        end select
    end subroutine

    subroutine close_measure(data)
        class(*), optional, intent(inout) :: data

        select type(data)
        type is(QDialog)
            call data%reject()
        end select
    end subroutine close_measure
end module forcad_studio_measure_dialog
