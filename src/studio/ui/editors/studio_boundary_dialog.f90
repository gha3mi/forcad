module studio_boundary_dialog
    use qt, only: QWidget,QDialog,QDialog_Accepted,QDialogButtonBox,QDialogButtonBox_Cancel,QDialogButtonBox_AcceptRole, &
        QComboBox,QCheckBox,QTreeWidget,QTreeWidgetItem,QAbstractItemView_MultiSelection,QRegularExpressionValidator,QGridLayout,QLabel,QLineEdit,QPushButton
    use studio_selection, only: selection_set_t,selection_target_t,selection_control
    use studio_construction_dialog, only: construction_choices,construction_target_label
    use studio_boundary_operations, only: boundary_label,boundary_side_label,boundary_input_count,boundary_input_rank, &
        publish_boundary_feature,boundary_corners,annotate_boundary_draft
    use studio_construction_draft, only: construction_draft,prepare_single_draft
    use studio_single_patch, only: studio_patch_catalog
    use studio_units, only: length_caption,model_length
    use studio_forcad, only: rk,studio_native_patch,multipatch_join
    use studio_presentation_text, only: integer_text
    use studio_parameter_editor, only: parse_parameter_number,parameter_number_pattern
    use studio_status_hints, only: publish_window_status
    use studio_theme, only: studio_style_primary
    implicit none(type,external)
    private
    public :: edit_boundary_feature

    type :: boundary_editor
        type(studio_patch_catalog),pointer :: catalog=>null()
        type(selection_target_t),allocatable :: available(:)
        type(selection_set_t) :: selection
        type(QTreeWidget) :: vertices
        type(QLabel) :: labels(6)
        type(QLineEdit) :: outgoing
        integer,allocatable :: indices(:)
        integer :: n=0
    end type
contains
    subroutine edit_boundary_feature(parent,catalog,mode,first,active,model_unit,display_unit,selection,preview,error)
        class(QWidget),intent(in) :: parent
        type(studio_patch_catalog),target,intent(inout) :: catalog
        integer,intent(in) :: mode,first,active,model_unit,display_unit
        type(selection_set_t),intent(in) :: selection
        type(construction_draft),allocatable,intent(out) :: preview
        character(:),allocatable,intent(out) :: error
        type(boundary_editor),target :: editor
        type(QDialog),target :: dialog
        type(QGridLayout) :: grid
        type(QComboBox) :: picks(6),order
        type(QCheckBox) :: asymmetric
        type(QLineEdit) :: length
        type(QRegularExpressionValidator) :: decimal
        type(QDialogButtonBox) :: buttons
        type(QPushButton) :: show_preview
        type(QLineEdit) :: title
        type(QLabel) :: label
        type(selection_target_t),allocatable :: selected(:)
        type(studio_native_patch) :: candidate
        type(QTreeWidgetItem) :: item
        integer :: i,j,n,row,created,kind,side_sources(6),side_axes(2,6)
        integer,allocatable :: corners(:)
        logical,allocatable :: chosen(:)
        logical :: auto
        real(rk) :: distance,second
        real(rk),allocatable :: trim_points(:,:,:)
        character(:),allocatable :: caption
        editor%catalog=>catalog
        editor%selection=selection
        editor%available=construction_choices(catalog,selection,first,boundary_input_rank(mode))
        n=boundary_input_count(mode)
        editor%n=n
        error='Choose four curve or edge boundaries for a surface, or six surface or face boundaries for a volume.'
        if(mode>=3)error='Choose a profile with an interior corner between two straight segments.'
        if(size(editor%available)<n)return
        dialog=QDialog(parent)
        call dialog%setWindowTitle(trim(boundary_label(mode)))
        grid=QGridLayout(dialog)
        call grid%setContentsMargins(14,12,14,12)
        row=0
        if(mode<=2)then
            label=QLabel('Boundary order')
            call grid%addWidget(label,row,0)
            order=QComboBox()
            call order%setObjectName('studioFillOrder')
            call order%addItem('Match automatically')
            call order%addItem('Use parameter-side order')
            call grid%addWidget(order,row,1)
            row=row+1
        end if
        do i=1,n
            editor%labels(i)=QLabel('Profile')
            call grid%addWidget(editor%labels(i),row,0)
            picks(i)=QComboBox()
            call picks(i)%setObjectName('studioFillBoundary'//integer_text(i))
            do j=1,size(editor%available)
                call picks(i)%addItem(construction_target_label(catalog,editor%available(j)))
            end do
            j=i-1
            if(mode>=3)then
                do j=0,size(editor%available)-1
                    if(editor%available(j+1)%id==active.and.editor%available(j+1)%feature==0)exit
                end do
                if(j>=size(editor%available))j=0
            end if
            call picks(i)%setCurrentIndex(j)
            call picks(i)%setAccessibleName('Source '//integer_text(i))
            call grid%addWidget(picks(i),row,1,1,2)
            row=row+1
        end do
        if(mode<=2)then
            call change_order(0,editor)
            call order%currentIndexChanged%connect(change_order,editor)
        else
            label=QLabel('Corners')
            call grid%addWidget(label,row,0)
            editor%vertices=QTreeWidget()
            call editor%vertices%setObjectName('studioCornerVertices')
            call editor%vertices%setAccessibleName('Corners to modify')
            call editor%vertices%setHeaderHidden(.true.)
            call editor%vertices%setSelectionMode(QAbstractItemView_MultiSelection)
            call editor%vertices%setMaximumHeight(108)
            call grid%addWidget(editor%vertices,row,1,1,2)
            call refresh_vertices(picks(1)%currentIndex(),editor)
            call picks(1)%currentIndexChanged%connect(refresh_vertices,editor)
            row=row+1
            caption=length_caption(trim(merge('Radius  ','Setback ',mode==3)),display_unit)
            label=QLabel(caption)
            call grid%addWidget(label,row,0)
            decimal=QRegularExpressionValidator(parameter_number_pattern,dialog)
            length=length_field(caption,'studioCornerSize')
            call grid%addWidget(length,row,1)
            row=row+1
            if(mode==4)then
                asymmetric=QCheckBox('Different outgoing setback')
                call asymmetric%setObjectName('studioAsymmetricSetback')
                call grid%addWidget(asymmetric,row,0)
                editor%outgoing=length_field(length_caption('Outgoing setback',display_unit),'studioOutgoingSetback')
                call editor%outgoing%setEnabled(.false.)
                call grid%addWidget(editor%outgoing,row,1)
                call asymmetric%toggled%connect(change_setback,editor)
                row=row+1
            end if
        end if
        label=QLabel('Result name')
        call grid%addWidget(label,row,0)
        title=QLineEdit()
        call title%setText(trim(boundary_label(mode)))
        call title%setAccessibleName('Result name')
        call grid%addWidget(title,row,1,1,2)
        buttons=QDialogButtonBox(QDialogButtonBox_Cancel,dialog)
        show_preview=buttons%addButton('Preview',QDialogButtonBox_AcceptRole)
        call show_preview%setObjectName('studioBoundaryPreview')
        call studio_style_primary(show_preview)
        call buttons%accepted%connect(accept,dialog)
        call buttons%rejected%connect(cancel,dialog)
        call grid%addWidget(buttons,row+1,0,1,3)
        error=''
        do while(dialog%exec()==QDialog_Accepted)
            selected=[(editor%available(picks(i)%currentIndex()+1),i=1,n)]
            auto=.true.
            distance=0
            second=0
            if(mode<=2)then
                auto=order%currentIndex()==0
            else
                allocate(chosen(size(editor%indices)))
                do i=1,size(chosen)
                    item=editor%vertices%topLevelItem(i-1)
                    chosen(i)=item%isSelected()
                end do
                corners=pack(editor%indices,chosen)
                deallocate(chosen)
                if(.not.parse_parameter_number(decimal,length%text(),distance))then
                    call publish_window_status(dialog,'Enter a finite radius or setback in the displayed unit.',warning=.true.,blocking=.true.)
                    cycle
                end if
                second=distance
                if(mode==4)then
                    if(asymmetric%isChecked())then
                        if(.not.parse_parameter_number(decimal,editor%outgoing%text(),second))then
                            call publish_window_status(dialog,'Enter a finite outgoing setback in the displayed unit.',warning=.true.,blocking=.true.)
                            cycle
                        end if
                    end if
                end if
                distance=model_length(distance,model_unit,display_unit)
                second=model_length(second,model_unit,display_unit)
            end if
            call publish_boundary_feature(catalog,mode,selected,0,distance,title%text(),kind,created,error,corners=corners, &
                second_distance=second,auto_arrange=auto,side_sources=side_sources,side_axes=side_axes,trim_points=trim_points,candidate=candidate)
            if(len(error)==0)call prepare_single_draft(preview,candidate,title%text(),0,multipatch_join(),error)
            if(len(error)==0)then
                call annotate_boundary_draft(preview,mode,side_sources,side_axes,trim_points)
                exit
            end if
            call publish_window_status(dialog,error,warning=.true.,blocking=.true.)
        end do
        call publish_window_status(dialog,'',blocking=.true.)
        error=''
        call dialog%delete()
    end subroutine

    function length_field(caption,name) result(field)
        character(*),intent(in) :: caption,name
        type(QLineEdit) :: field
        field=QLineEdit()
        call field%setText('1')
        call field%setObjectName(name)
        call field%setAccessibleName(caption)
    end function

    subroutine refresh_vertices(index,data)
        integer,intent(in) :: index
        class(*),optional,intent(inout) :: data
        type(QTreeWidgetItem) :: item
        integer :: i,j
        logical :: picked
        select type(e=>data)
        type is(boundary_editor)
            if(index<0)return
            call e%vertices%clear()
            associate(profile=>e%available(index+1))
                e%indices=boundary_corners(e%catalog,profile)
                picked=.false.
                do i=1,size(e%indices)
                    item=QTreeWidgetItem(e%vertices,['Control '//integer_text(e%indices(i))])
                    do j=1,e%selection%count()
                        associate(t=>e%selection%items(j))
                            if(t%category/=selection_control.or.profile%feature/=0.or.t%rank/=profile%rank.or.t%id/=profile%id.or.t%item/=e%indices(i))cycle
                            call item%setSelected(.true.)
                            picked=.true.
                        end associate
                    end do
                end do
                if(.not.picked.and.size(e%indices)>0)then
                    item=e%vertices%topLevelItem(0)
                    call item%setSelected(.true.)
                end if
                if(size(e%indices)==0)item=QTreeWidgetItem(e%vertices,['No eligible corners'])
            end associate
        end select
    end subroutine

    subroutine change_order(index,data)
        integer,intent(in) :: index
        class(*),optional,intent(inout) :: data
        integer :: i
        select type(e=>data)
        type is(boundary_editor)
            do i=1,e%n
                if(index==1)then
                    call e%labels(i)%setText(trim(boundary_side_label(i)))
                else if(i==1)then
                    call e%labels(i)%setText('Input 1 (U min)')
                else
                    call e%labels(i)%setText('Input '//integer_text(i))
                end if
            end do
        end select
    end subroutine

    subroutine change_setback(checked,data)
        logical,intent(in) :: checked
        class(*),optional,intent(inout) :: data
        select type(e=>data)
        type is(boundary_editor)
            call e%outgoing%setEnabled(checked)
        end select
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
