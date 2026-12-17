submodule(studio_ui) studio_ui_coordinates
    use forcad, only: coordinate_frame, make_coordinate_frame
    use studio_tool_style, only: tool_row, tool_field, tool_shortcuts, exit_coordinates, transform_pivot_selector
    use studio_state, only: sync_tool_row
    use studio_document, only: commit_working_frames
    use studio_coordinate_frames, only: frame_collection
    use studio_construction, only: selected_coordinate_frame
    use studio_parameter_editor, only: focus_exact_input
    implicit none(type,external)

    character(*),parameter :: xyz='XYZ'
    integer,parameter :: offset_row=4,pivot_row=5
contains
    module procedure build_coordinate_bar
        use studio_theme,only: studio_style_primary
        type(QHBoxLayout) :: row,fields
        type(QPushButton) :: dismiss
        integer :: i,j

        associate(c=>s%coordinates)
            c%bar=QWidget(parent)
            call c%bar%setObjectName('studioCoordinateBar')
            call c%bar%setProperty('liveTool',.true.)
            row=QHBoxLayout(c%bar)
            call tool_row(row)
            c%title=QLineEdit(parent=c%bar)
            call tool_field(c%title)
            call c%title%setObjectName('studioFrameName')
            call c%title%setAccessibleName('Frame name')
            call row%addWidget(c%title,1)
            c%pivot=transform_pivot_selector('studioTransformPivotMode')
            call row%addWidget(c%pivot)
            c%selector=QComboBox(c%bar)
            call c%selector%setObjectName('studioCoordinateVector')
            call c%selector%setAccessibleName('Vector to edit')
            call row%addWidget(c%selector)
            c%decimal=QRegularExpressionValidator(parameter_number_pattern,c%bar)
            do j=1,size(c%rows)
                c%rows(j)=QWidget(c%bar)
                fields=QHBoxLayout(c%rows(j))
                call fields%setContentsMargins(0,0,0,0)
                call fields%setSpacing(4)
                do i=1,3
                    associate(field=>c%field(i,j))
                        field=QLineEdit(parent=c%rows(j))
                        call tool_field(field)
                        call field%setValidator(c%decimal)
                        call field%setObjectName('studioVector'//integer_text(j)//xyz(i:i))
                        call fields%addWidget(QLabel(xyz(i:i)))
                        call fields%addWidget(field,1)
                    end associate
                end do
                call row%addWidget(c%rows(j),3)
            end do
            c%apply=QPushButton('',c%bar)
            call c%apply%setObjectName('studioCoordinateAction')
            call studio_style_primary(c%apply)
            call row%addWidget(c%apply)
            call row%addStretch()
            dismiss=QPushButton('')
            call dismiss%setAccessibleName('Exit coordinate editing')
            call set_status_hint(dismiss,'Exit coordinate editing · Esc')
            call s%strip%add_exit(dismiss,exit_coordinates)
            call dismiss%clicked%connect(exit_editor,s)
            call c%selector%currentIndexChanged%connect(change_vector,s)
            call c%pivot%currentIndexChanged%connect(change_pivot,s)
            call c%apply%clicked%connect(finish_edit,s)
            call tool_shortcuts(c%bar,s,exit_editor,finish_edit)
            call stack%addWidget(c%bar)
            call c%bar%hide()
        end associate
    end procedure

    module procedure open_coordinate_bar
        type(coordinate_frame) :: picked
        character(:),allocatable :: caption,guidance,name
        integer :: i,j,n
        integer,allocatable :: ids(:)
        logical :: usable
        real(dp) :: values(3,5)

        if(s%home_active)return
        associate(c=>s%coordinates)
            c%active=.false.
            c%affine=affine
            c%editing=edit_active
            c%initial=s%document%frames%current()
            c%frame_id=s%document%frames%active
            c%model_unit=s%document%model_unit
            c%unit=active_length_unit(s)
            c%stamp=document_undo_stamp(s%document)
            c%document=s%document%document_revision
            call c%title%setVisible(.not.affine)
            call c%pivot%setVisible(affine)
            call c%selector%clear()
            values=0.0_dp
            if(affine)then
                call selected_geometry(s,c%kind,ids,name)
                if(size(ids)==0)return
                c%group=s%selected_multipatch
                c%first=ids(1)
                do i=1,3
                    values(i,i)=1.0_dp
                    call c%selector%addItem('Row '//xyz(i:i))
                end do
                call c%selector%addItem(length_caption('Offset',c%unit))
                call c%pivot%setCurrentIndex(s%transform_pivot_mode)
                values(:,pivot_row)=display_length(s%transform_custom_pivot,c%model_unit,c%unit)
                call c%apply%setText('Transform')
                guidance=name//' · '//s%document%frames%name_at(c%frame_id)//' · Choose an output row and enter its X, Y and Z coefficients.'
            else
                if(edit_active.and.c%frame_id==0)return
                if(.not.edit_active.and.s%selection%count()>0)then
                    call selected_coordinate_frame(s%selection%items,picked,usable,s%document%patches)
                    if(usable)c%initial=picked
                end if
                if(edit_active)then
                    call c%title%setText(s%document%frames%name_at(c%frame_id))
                    call c%apply%setText('Update')
                    guidance='World coordinates · Linked features move with the working frame.'
                else
                    n=s%document%frames%count()+1
                    do while(s%document%frames%index_of('Frame '//integer_text(n))>=0)
                        n=n+1
                    end do
                    call c%title%setText('Frame '//integer_text(n))
                    call c%apply%setText('Create')
                    guidance='New working frame · Set the origin, X direction and Z normal in World coordinates.'
                end if
                call c%title%setReadOnly(edit_active)
                values(:,1)=display_length(c%initial%origin,c%model_unit,c%unit)
                values(:,2)=c%initial%axes(:,1)
                values(:,3)=c%initial%axes(:,3)
                call c%selector%addItem(length_caption('Origin',c%unit))
                call c%selector%addItem('X direction')
                call c%selector%addItem('Z normal')
            end if
            do j=1,merge(5,3,affine)
                caption=length_caption('Pivot',c%unit)
                if(j/=pivot_row)caption=c%selector%itemText(j-1)
                do i=1,3
                    call c%field(i,j)%setText(number_text(values(i,j)))
                    call c%field(i,j)%setProperty('cursorPosition',0)
                    call c%field(i,j)%setAccessibleName(caption//' '//xyz(i:i))
                end do
            end do
            call set_status_hint(c%apply,c%apply%text()//' · Enter to finish · Esc to leave')
            c%active=.true.
            if(affine)call change_pivot(s%transform_pivot_mode,s)
            call c%selector%setCurrentIndex(0)
            call change_vector(0,s)
            call sync_tool_row(s)
            if(affine.or.edit_active)then
                call focus_exact_input(c%field(1,1))
            else
                call focus_exact_input(c%title)
            end if
            call s%status%showMessage(guidance,5000)
        end associate
    end procedure

    subroutine change_pivot(index,data)
        integer,intent(in) :: index
        class(*),intent(inout),optional :: data
        select type(s=>data)
        type is(studio_t)
            associate(c=>s%coordinates)
                if(.not.c%active.or..not.c%affine)return
                if(index==2)then
                    if(c%selector%count()<pivot_row)call c%selector%addItem(length_caption('Pivot',c%unit))
                    call c%selector%setCurrentIndex(pivot_row-1)
                else if(c%selector%count()==pivot_row)then
                    if(c%selector%currentIndex()==pivot_row-1)call c%selector%setCurrentIndex(0)
                    call c%selector%removeItem(pivot_row-1)
                end if
            end associate
        end select
    end subroutine

    subroutine change_vector(index,data)
        integer,intent(in) :: index
        class(*),intent(inout),optional :: data
        integer :: i
        select type(s=>data)
        type is(studio_t)
            if(.not.s%coordinates%active)return
            do i=1,size(s%coordinates%rows)
                call s%coordinates%rows(i)%setVisible(i==index+1)
            end do
        end select
    end subroutine

    subroutine exit_editor(data)
        class(*),intent(inout),optional :: data
        select type(s=>data)
        type is(studio_t)
            s%coordinates%active=.false.
            call sync_tool_row(s)
            call s%surface%setFocus()
        end select
    end subroutine

    subroutine finish_edit(data)
        class(*),intent(inout),optional :: data
        real(dp) :: v(3,5)
        integer :: i,j
        character(:),allocatable :: error
        select type(s=>data)
        type is(studio_t)
            associate(c=>s%coordinates)
                if(.not.c%active)return
                if(c%stamp/=document_undo_stamp(s%document).or.c%document/=s%document%document_revision.or. &
                   c%model_unit/=s%document%model_unit.or.c%unit/=active_length_unit(s).or.c%frame_id/=s%document%frames%active)then
                    call exit_editor(s)
                    call s%status%showMessage('The project or working frame changed. Start the edit again.',4500)
                    return
                end if
                v=0.0_dp
                do j=1,c%selector%count()
                    do i=1,3
                        if(parse_parameter_number(c%decimal,c%field(i,j)%text(),v(i,j)))cycle
                        call c%selector%setCurrentIndex(j-1)
                        call focus_exact_input(c%field(i,j))
                        call s%status%showMessage('Enter a finite value for '//c%field(i,j)%accessibleName(),4500,warning=.true.)
                        return
                    end do
                end do
                if(c%affine)then
                    call commit_matrix(s,v,error)
                else
                    call commit_frame(s,v,error)
                end if
                if(len(error)>0)then
                    call s%status%showMessage(error,5000,warning=.true.)
                else
                    call exit_editor(s)
                end if
            end associate
        end select
    end subroutine

    subroutine commit_frame(s,v,error)
        type(studio_t),intent(inout) :: s
        real(dp),intent(in) :: v(3,5)
        character(:),allocatable,intent(out) :: error
        type(coordinate_frame) :: frame
        type(frame_collection) :: next
        character(:),allocatable :: action
        logical :: valid,changed

        associate(c=>s%coordinates)
            call make_coordinate_frame(model_length(v(:,1),c%model_unit,c%unit),v(:,2),v(:,3),frame,valid)
            if(.not.valid)then
                error='Use two nonzero, nonparallel axis directions.'
                return
            end if
            next=s%document%frames
            if(c%editing)then
                action='Edit frame'
                where(v(:,1)==display_length(c%initial%origin,c%model_unit,c%unit))frame%origin=c%initial%origin
                if(all(v(:,2)==c%initial%axes(:,1)).and.all(v(:,3)==c%initial%axes(:,3)))frame%axes=c%initial%axes
                next%entries(next%active)%placement=frame
                error=''
                if(s%document%frames%equivalent(next))return
            else
                action='Create frame'
                if(.not.next%append(c%title%text(),frame))then
                    error='Enter a unique frame name. World is reserved.'
                    call focus_exact_input(c%title)
                    return
                end if
            end if
            changed=commit_working_frames(s%document,next,action,error)
            if(.not.changed)return
            if(c%editing)then
                s%live_scene%valid=.false.
                call refresh_inspector(s)
                call refresh_knot_table(s)
                call repaint_all(s)
            end if
            call refresh_probe_coordinates(s)
            call reset_transform_values(s)
            call sync_controls(s)
            call s%surface%update()
            call s%status%showMessage('Working frame · '//next%name_at(next%active),4500)
        end associate
    end subroutine

    subroutine commit_matrix(s,v,error)
        type(studio_t),intent(inout),target :: s
        real(dp),intent(in) :: v(3,5)
        character(:),allocatable,intent(out) :: error
        type(affine_transform_t) :: transform
        integer :: kind,mode
        integer,allocatable :: ids(:)
        character(:),allocatable :: name
        real(dp) :: custom(3),center(3)

        associate(c=>s%coordinates)
            error='The selection changed. Start the transform again.'
            call selected_geometry(s,kind,ids,name)
            if(size(ids)==0.or.s%selection%count()>1.or.kind/=c%kind.or.c%group/=s%selected_multipatch)return
            if(c%first/=ids(1))return
            transform%linear=transpose(v(:,:3))
            transform%offset=model_length(v(:,offset_row),c%model_unit,c%unit)
            mode=c%pivot%currentIndex()
            custom=s%transform_custom_pivot
            if(mode==2)then
                where(v(:,pivot_row)/=display_length(custom,c%model_unit,c%unit))custom=model_length(v(:,pivot_row),c%model_unit,c%unit)
                transform%pivot=custom
            end if
            call transform%resolve_frame(c%initial)
            if(mode==0)then
                center=geometry_center(s%document%scene,s%document%patches,spread(kind,1,size(ids)),ids)
                transform%pivot=center
            end if
            call apply_geometry_transform(s,transform,fit_after=.false.,error_out=error)
            if(len(error)>0)return
            s%transform_pivot_mode=mode
            s%transform_custom_pivot=custom
            call reset_transform_values(s)
        end associate
    end subroutine
end submodule studio_ui_coordinates
