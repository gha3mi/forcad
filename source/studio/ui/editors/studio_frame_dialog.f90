module studio_frame_dialog
    use forcad, only: rk,coordinate_frame,make_coordinate_frame
    use qt, only: QWidget,QDialog,QDialog_Accepted,QDialogButtonBox,QDialogButtonBox_Cancel,QDialogButtonBox_AcceptRole, &
        QComboBox,QLineEdit,QGridLayout,QLabel,QPushButton,QRegularExpressionValidator
    use studio_document, only: studio_document_t,commit_working_frames
    use studio_construction, only: selected_coordinate_frame
    use studio_coordinate_frames, only: frame_collection
    use studio_selection, only: selection_set_t
    use studio_parameter_editor, only: parameter_number_pattern,parse_parameter_number
    use studio_presentation_text, only: integer_text
    use studio_units, only: length_caption,display_length,model_length
    use studio_status_hints, only: publish_window_status
    use studio_theme, only: studio_style_primary
    implicit none(type,external)
    private
    public :: choose_frame,define_frame

contains
    subroutine choose_frame(parent,frames,index,source)
        class(QWidget),intent(in) :: parent
        type(frame_collection),intent(in) :: frames
        integer,intent(out) :: index
        integer,optional,intent(out) :: source
        type(QDialog),target :: dialog
        type(QGridLayout) :: grid
        type(QComboBox) :: options,from
        type(QDialogButtonBox) :: buttons
        integer :: i,row
        dialog=QDialog(parent)
        grid=QGridLayout(dialog)
        options=QComboBox(dialog)
        do i=0,frames%count()
            call options%addItem(frames%name_at(i))
        end do
        row=0
        if(present(source))then
            source=-1
            call dialog%setWindowTitle('Align selection')
            from=QComboBox(dialog)
            call from%setObjectName('studioAlignFrom')
            call from%setAccessibleName('Source frame')
            do i=0,frames%count()
                call from%addItem(frames%name_at(i))
            end do
            call from%setCurrentIndex(frames%active)
            call grid%addWidget(QLabel('From',dialog),0,0)
            call grid%addWidget(from,0,1)
            row=1
            call options%setObjectName('studioAlignTo')
            call options%setAccessibleName('Destination frame')
            call options%setCurrentIndex(merge(1,0,frames%active==0.and.frames%count()>0))
            call grid%addWidget(QLabel('To',dialog),row,0)
        else
            call dialog%setWindowTitle('Working frame')
            call options%setObjectName('studioFrameChoice')
            call options%setAccessibleName('Working frame')
            call options%setCurrentIndex(frames%active)
            call grid%addWidget(QLabel('Use coordinates in',dialog),row,0)
        end if
        call grid%addWidget(options,row,1)
        call add_buttons(dialog,buttons,'Apply')
        call grid%addWidget(buttons,row+1,0,1,2)
        index=-1
        if(dialog%exec()==QDialog_Accepted)then
            index=options%currentIndex()
            if(present(source))source=from%currentIndex()
        end if
        call dialog%delete()
    end subroutine choose_frame

    subroutine define_frame(parent,document,selection,display_unit,changed,edit_active)
        class(QWidget),intent(in) :: parent
        type(studio_document_t),intent(inout) :: document
        type(selection_set_t),intent(in) :: selection
        integer,intent(in) :: display_unit
        logical,intent(out) :: changed
        logical,optional,intent(in) :: edit_active
        type(QDialog),target :: dialog
        type(QGridLayout) :: grid
        type(QLineEdit) :: title,inputs(3,3)
        type(QLabel) :: label
        type(QRegularExpressionValidator) :: validator
        type(QDialogButtonBox) :: buttons
        type(coordinate_frame) :: frame,initial
        type(frame_collection) :: next
        character(:),allocatable :: error,caption
        character(32) :: number
        character(*),parameter :: axes='XYZ'
        integer :: row,i,j,n
        logical :: usable,editing
        real(rk) :: values(3,3)

        changed=.false.
        editing=.false.
        if(present(edit_active))editing=edit_active
        if(editing.and.document%frames%active==0)return
        initial=document%frames%current()
        usable=.false.
        if(.not.editing.and.selection%count()>0)then
            call selected_coordinate_frame(selection%items,frame,usable,document%patches)
            if(usable)initial=frame
        end if
        dialog=QDialog(parent)
        call dialog%setWindowTitle('New coordinate frame')
        call dialog%setObjectName('studioFrameDialog')
        grid=QGridLayout(dialog)
        title=QLineEdit()
        call title%setObjectName('studioFrameName')
        n=document%frames%count()+1
        do while(document%frames%index_of('Frame '//integer_text(n))>=0)
            n=n+1
        end do
        call title%setText('Frame '//integer_text(n))
        if(editing)then
            call dialog%setWindowTitle('Edit working frame')
            call title%setText(document%frames%name_at(document%frames%active))
            call title%setReadOnly(.true.)
        end if
        label=QLabel('Name',dialog)
        call grid%addWidget(label,0,0)
        call grid%addWidget(title,0,1,1,3)
        caption='Enter the origin and axis directions in World coordinates.'
        if(editing)caption='World coordinates. Linked features move with this frame.'
        if(usable)caption='World coordinates from the selection. Adjust before creating.'
        label=QLabel(caption,dialog)
        call grid%addWidget(label,1,0,1,4)
        values(:,1)=display_length(initial%origin,document%model_unit,display_unit)
        values(:,2)=initial%axes(:,1)
        values(:,3)=initial%axes(:,3)
        validator=QRegularExpressionValidator(parameter_number_pattern,dialog)
        do i=1,3
            label=QLabel(axes(i:i),dialog)
            call grid%addWidget(label,2,i)
        end do
        do row=1,3
            select case(row)
            case(1)
                caption=length_caption('Origin',display_unit)
            case(2)
                caption='X direction'
            case default
                caption='Z normal'
            end select
            label=QLabel(caption,dialog)
            call grid%addWidget(label,2+row,0)
            do i=1,3
                inputs(i,row)=QLineEdit()
                call inputs(i,row)%setObjectName('studioFrameRow'//integer_text(row)//axes(i:i))
                call inputs(i,row)%setValidator(validator)
                call inputs(i,row)%setAccessibleName(caption//' '//axes(i:i))
                write(number,'(g0.17)')values(i,row)
                call inputs(i,row)%setText(trim(adjustl(number)))
                call grid%addWidget(inputs(i,row),2+row,i)
            end do
        end do
        caption='Create and use'
        if(editing)caption='Update frame'
        call add_buttons(dialog,buttons,caption)
        call grid%addWidget(buttons,6,0,1,4)
        do while(dialog%exec()==QDialog_Accepted)
            error=''
            do j=1,3
                do i=1,3
                    if(.not.parse_parameter_number(validator,inputs(i,j)%text(),values(i,j)))error='Enter finite coordinates and directions.'
                end do
            end do
            if(len(error)==0)then
                call make_coordinate_frame(model_length(values(:,1),document%model_unit,display_unit),values(:,2),values(:,3),frame,usable)
                if(.not.usable)error='Use two nonzero, nonparallel axis directions.'
            end if
            if(len(error)==0)then
                next=document%frames
                caption='Create frame'
                if(editing)then
                    caption='Edit frame'
                    if(all(values(:,1)==display_length(initial%origin,document%model_unit,display_unit)))frame%origin=initial%origin
                    if(all(values(:,2)==initial%axes(:,1)).and.all(values(:,3)==initial%axes(:,3)))frame%axes=initial%axes
                    next%entries(next%active)%placement=frame
                    if(document%frames%equivalent(next))exit
                else if(.not.next%append(title%text(),frame))then
                    error='Enter a unique frame name. World is reserved.'
                end if
            end if
            if(len(error)==0)then
                changed=commit_working_frames(document,next,caption,error)
                if(changed)exit
            end if
            call publish_window_status(dialog,error,warning=.true.,blocking=.true.)
        end do
        call publish_window_status(dialog,'',blocking=.true.)
        call dialog%delete()
    end subroutine define_frame

    subroutine add_buttons(dialog,buttons,text)
        type(QDialog),target,intent(inout) :: dialog
        type(QDialogButtonBox),intent(out) :: buttons
        character(*),intent(in) :: text
        type(QPushButton) :: apply
        buttons=QDialogButtonBox(QDialogButtonBox_Cancel,dialog)
        apply=buttons%addButton(text,QDialogButtonBox_AcceptRole)
        call apply%setObjectName('studioFrameApply')
        call studio_style_primary(apply)
        call buttons%accepted%connect(accept,dialog)
        call buttons%rejected%connect(cancel,dialog)
    end subroutine add_buttons

    subroutine accept(data)
        class(*),optional,intent(inout) :: data
        select type(dialog=>data)
        type is(QDialog)
            call dialog%accept()
        end select
    end subroutine
    subroutine cancel(data)
        class(*),optional,intent(inout) :: data
        select type(dialog=>data)
        type is(QDialog)
            call dialog%reject()
        end select
    end subroutine
end module
