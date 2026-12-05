module studio_boundary_dialog
    use qt, only: QWidget,QDialog,QDialog_Accepted,QDialogButtonBox,QDialogButtonBox_Cancel,QDialogButtonBox_AcceptRole, &
        QComboBox,QSpinBox,QDoubleSpinBox,QGridLayout,QLabel,QLineEdit,QPushButton
    use studio_selection, only: selection_set_t,selection_target_t
    use studio_construction_dialog, only: construction_choices,construction_target_label
    use studio_boundary_operations, only: boundary_label,boundary_input_count,boundary_input_rank,publish_boundary_feature
    use studio_single_patch, only: studio_patch_catalog
    use studio_units, only: length_caption,model_length
    use studio_forcad, only: rk
    use studio_presentation_text, only: integer_text
    use studio_status_hints, only: publish_window_status
    use studio_theme, only: studio_style_primary
    implicit none(type,external)
    private
    public :: edit_boundary_feature
contains
    subroutine edit_boundary_feature(parent,catalog,mode,first,active,vertex,model_unit,display_unit,kind,error,selection)
        class(QWidget),intent(in) :: parent
        type(studio_patch_catalog),intent(inout) :: catalog
        integer,intent(in) :: mode,first,active,vertex,model_unit,display_unit
        integer,intent(out) :: kind
        character(:),allocatable,intent(out) :: error
        type(selection_set_t),intent(in) :: selection
        type(QDialog),target :: dialog
        type(QGridLayout) :: grid
        type(QComboBox) :: picks(6)
        type(QSpinBox) :: corner
        type(QDoubleSpinBox) :: length
        type(QDialogButtonBox) :: buttons
        type(QPushButton) :: apply
        type(QLineEdit) :: title
        type(QLabel) :: label
        type(selection_target_t),allocatable :: available(:),selected(:)
        character(5),parameter :: sides(6)=[character(5)::'U min','U max','V min','V max','W min','W max']
        integer :: i,j,n,rank,row,created,corner_id
        real(rk) :: distance
        character(:),allocatable :: caption
        kind=0
        rank=boundary_input_rank(mode)
        n=boundary_input_count(mode)
        if(mode<=2)then
            available=construction_choices(catalog,selection,first,rank)
        else
            available=construction_choices(catalog,selection_set_t(),first,rank)
        end if
        error='Choose four curve or edge boundaries for a surface, or six surface or face boundaries for a volume.'
        if(mode>=3)error='Create a planar polyline with an interior corner first.'
        if(size(available)<n)return
        dialog=QDialog(parent)
        call dialog%setWindowTitle(trim(boundary_label(mode)))
        grid=QGridLayout(dialog)
        call grid%setContentsMargins(14,12,14,12)
        do i=1,n
            caption=trim(sides(i))
            if(mode>=3)caption='Profile'
            label=QLabel(caption)
            call grid%addWidget(label,i-1,0)
            picks(i)=QComboBox()
            call picks(i)%setObjectName('studioFillBoundary'//integer_text(i))
            call picks(i)%setAccessibleName(caption)
            do j=1,size(available)
                call picks(i)%addItem(construction_target_label(catalog,available(j)))
            end do
            j=i-1
            if(mode>=3.and.any(available%id==active))j=findloc(available%id,active,dim=1)-1
            call picks(i)%setCurrentIndex(j)
            call grid%addWidget(picks(i),i-1,1)
        end do
        row=n
        if(mode>=3)then
            label=QLabel('Vertex index')
            call grid%addWidget(label,row,0)
            corner=QSpinBox()
            call corner%setRange(2,huge(1)-1)
            call corner%setValue(max(2,vertex))
            call corner%setAccessibleName('Interior polyline vertex')
            call grid%addWidget(corner,row,1)
            row=row+1
            caption=length_caption(trim(merge('Radius  ','Setback ',mode==3)),display_unit)
            label=QLabel(caption)
            call grid%addWidget(label,row,0)
            length=QDoubleSpinBox()
            call length%setDecimals(8)
            call length%setRange(0.0d0,huge(1.0d0))
            call length%setValue(1.0d0)
            call length%setAccessibleName(caption)
            call grid%addWidget(length,row,1)
            row=row+1
        end if
        label=QLabel('Result name')
        call grid%addWidget(label,row,0)
        title=QLineEdit()
        call title%setText(trim(boundary_label(mode)))
        call title%setAccessibleName('Result name')
        call grid%addWidget(title,row,1)
        buttons=QDialogButtonBox(QDialogButtonBox_Cancel,dialog)
        apply=buttons%addButton('Create',QDialogButtonBox_AcceptRole)
        call apply%setObjectName('studioBoundaryApply')
        call studio_style_primary(apply)
        call buttons%accepted%connect(accept,dialog)
        call buttons%rejected%connect(cancel,dialog)
        call grid%addWidget(buttons,row+1,0,1,2)
        error=''
        do while(dialog%exec()==QDialog_Accepted)
            selected=[(available(picks(i)%currentIndex()+1),i=1,n)]
            corner_id=0
            distance=0
            if(mode>=3)then
                corner_id=corner%value()
                distance=model_length(length%value(),model_unit,display_unit)
            end if
            call publish_boundary_feature(catalog,mode,selected,corner_id,distance,title%text(),kind,created,error)
            if(len(error)==0)exit
            call publish_window_status(dialog,error,warning=.true.,blocking=.true.)
        end do
        call publish_window_status(dialog,'',blocking=.true.)
        error=''
        call dialog%delete()
    end subroutine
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
