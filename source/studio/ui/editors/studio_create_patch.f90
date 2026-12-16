! Native dialog for adding an independent patch to the current ForCAD Studio session.
module studio_create_patch
    use forcad, only: coordinate_frame
    use studio_signals, only: connect_notification
    use studio_status_hints, only: set_status_hint, publish_window_status
    use, intrinsic :: iso_c_binding, only: c_double
    use qt, only: QButtonGroup, QComboBox, QDialog, QDialog_Accepted, QDialogButtonBox, QDialogButtonBox_AcceptRole, &
        QDialogButtonBox_Cancel, QDoubleSpinBox, QGridLayout, QHBoxLayout, QLabel, QLineEdit, QPushButton, &
        QSizePolicy_Fixed, QSizePolicy_Ignored, QVBoxLayout, QWidget
    use studio_units, only: unitless,length_caption,model_length
    use studio_scene, only: project_geometry_targets
    use studio_single_patch, only: add_single_patch, single_patch_count, single_patch_name, active_patch_id, &
        studio_patch_catalog
    use studio_theme, only: studio_style_primary
    implicit none(type, external)
    private
    public :: create_studio_patch,copy_patch_name

    character(len=7), parameter :: geometry_names(3)=[character(len=7)::'Curve','Surface','Volume']

    type :: patch_creator
        type(coordinate_frame) :: frame
        type(QDialog) :: dialog
        type(QComboBox) :: source
        type(QLineEdit) :: name
        type(QPushButton) :: kinds(3),add
        type(QDoubleSpinBox) :: offset(3)
        type(studio_patch_catalog), pointer :: catalog=>null()
        character(len=:), allocatable :: suggested_name
        integer,allocatable :: sources(:,:),source_variants(:)
        integer :: kind=0,copied_source=0,model_unit=unitless,display_unit=unitless
    end type patch_creator

contains

    integer function create_studio_patch(parent,initial_kind,model_unit,display_unit,catalog,frame,frame_name, &
        source_id,include_templates) result(kind)
        class(QWidget), intent(in) :: parent
        integer, intent(in) :: initial_kind
        integer,intent(in),optional::model_unit,display_unit
        type(studio_patch_catalog), intent(inout), target, optional :: catalog
        type(coordinate_frame),optional,intent(in) :: frame
        character(*),optional,intent(in) :: frame_name
        integer,intent(out),optional :: source_id
        logical,intent(in),optional :: include_templates
        type(patch_creator), target :: editor
        logical :: templates
        type(QVBoxLayout) :: layout
        type(QHBoxLayout) :: placement,types
        type(QButtonGroup) :: group
        type(QGridLayout) :: form
        type(QLabel) :: label
        type(QDialogButtonBox) :: buttons
        type(QPushButton) :: cancel
        integer :: rank,axis
        character(3), parameter :: axes='XYZ'

        kind=0
        if(present(source_id))source_id=0
        templates=.not.present(catalog)
        if(present(include_templates))templates=include_templates
        editor%sources=project_geometry_targets(templates,catalog)
        if(size(editor%sources,2)==0)then
            call publish_window_status(parent,'Create a patch to copy first.',warning=.true.)
            return
        end if
        if(present(frame))editor%frame=frame
        if(present(catalog))editor%catalog=>catalog
        if(present(model_unit))editor%model_unit=model_unit
        if(present(display_unit))editor%display_unit=display_unit
        editor%dialog=QDialog(parent)
        call editor%dialog%setObjectName('studioCreatePatchDialog')
        call editor%dialog%setWindowTitle('Offset copy')
        call editor%dialog%setMinimumWidth(464)
        layout=QVBoxLayout(editor%dialog)
        call layout%setContentsMargins(18,16,18,16)
        call layout%setSpacing(10)

        label=QLabel('Offset copy',editor%dialog)
        call label%setObjectName('studioDialogTitle')
        call layout%addWidget(label)
        call set_status_hint(editor%dialog,'Choose a source patch and place the copy with an optional offset.')

        form=QGridLayout()
        call form%setSpacing(8)
        call form%setColumnStretch(1,1)
        label=QLabel('Geometry type',editor%dialog)
        call form%addWidget(label,0,0)
        group=QButtonGroup(editor%dialog)
        call group%setExclusive(.true.)
        types=QHBoxLayout()
        call types%setSpacing(4)
        do rank=1,size(geometry_names)
            editor%kinds(rank)=QPushButton(trim(geometry_names(rank)),editor%dialog)
            call editor%kinds(rank)%setObjectName('studioCreatePatch'//trim(geometry_names(rank)))
            call editor%kinds(rank)%setCheckable(.true.)
            call editor%kinds(rank)%setProperty('autoDefault',.false.)
            call editor%kinds(rank)%setEnabled(any(editor%sources(1,:)==rank))
            call group%addButton(editor%kinds(rank),rank)
            call types%addWidget(editor%kinds(rank),1)
        end do
        call form%addLayout(types,0,1)

        label=QLabel('Source patch',editor%dialog)
        call form%addWidget(label,1,0)
        editor%source=QComboBox(editor%dialog)
        call editor%source%setObjectName('studioCreatePatchSource')
        call editor%source%setProperty('accessibleName','Source patch to copy')
        call editor%source%setMinimumHeight(30)
        call editor%source%setSizePolicy(QSizePolicy_Ignored,QSizePolicy_Fixed)
        call form%addWidget(editor%source,1,1)

        label=QLabel('Name',editor%dialog)
        call form%addWidget(label,2,0)
        editor%name=QLineEdit(parent=editor%dialog)
        call editor%name%setObjectName('studioCreatePatchName')
        call editor%name%setProperty('accessibleName','New patch name')
        call editor%name%setPlaceholderText('Enter a patch name')
        call editor%name%setMinimumHeight(30)
        call form%addWidget(editor%name,2,1)

        label=QLabel(length_caption('Offset',editor%display_unit),editor%dialog)
        if(present(frame_name))call label%setText(length_caption('Offset · '//frame_name,editor%display_unit))
        call set_status_hint(label,'Displacement along the displayed coordinate axes.')
        call form%addWidget(label,3,0)
        placement=QHBoxLayout()
        call placement%setSpacing(6)
        do axis=1,size(editor%offset)
            editor%offset(axis)=QDoubleSpinBox(editor%dialog)
            call editor%offset(axis)%setObjectName('studioCreatePatchOffset'//axes(axis:axis))
            call editor%offset(axis)%setProperty('accessibleName',axes(axis:axis)//' placement offset')
            call editor%offset(axis)%setPrefix(axes(axis:axis)//'  ')
            call editor%offset(axis)%setDecimals(4)
            call editor%offset(axis)%setRange(-huge(1.0_c_double),huge(1.0_c_double))
            call editor%offset(axis)%setSingleStep(0.25_c_double)
            call editor%offset(axis)%setMinimumHeight(30)
            call editor%offset(axis)%setSizePolicy(QSizePolicy_Ignored,QSizePolicy_Fixed)
            call placement%addWidget(editor%offset(axis),1)
        end do
        call form%addLayout(placement,3,1)
        call layout%addLayout(form)


        buttons=QDialogButtonBox(QDialogButtonBox_Cancel,editor%dialog)
        editor%add=buttons%addButton('Copy patch',QDialogButtonBox_AcceptRole)
        call editor%add%setObjectName('studioCreatePatchApply')
        call studio_style_primary(editor%add)
        call editor%add%setDefault(.true.)
        cancel=buttons%button(QDialogButtonBox_Cancel)
        call cancel%setObjectName('studioCreatePatchCancel')
        call cancel%setMinimumWidth(80)
        call layout%addWidget(buttons)

        rank=initial_kind
        if(.not.any(editor%sources(1,:)==rank))rank=editor%sources(1,1)
        call update_geometry(editor,rank)
        call group%idClicked%connect(geometry_changed,editor)
        call connect_notification(editor%source%currentIndexChanged,source_changed,editor)
        call connect_notification(editor%name%textChanged,name_changed,editor)
        call buttons%accepted%connect(add_patch,editor)
        call buttons%rejected%connect(cancel_patch,editor)
        call editor%name%setFocus()

        if(editor%dialog%exec()==QDialog_Accepted)then
            kind=editor%kind
            if(present(source_id))source_id=editor%copied_source
        end if
        call editor%dialog%delete()
    end function create_studio_patch

    subroutine update_geometry(editor,kind)
        type(patch_creator), intent(inout) :: editor
        integer, intent(in) :: kind
        integer :: variant

        if(kind==editor%kind.or.kind<1.or.kind>size(geometry_names))return
        ! Ignore index changes until the new list and its active source are ready.
        editor%kind=0
        call editor%kinds(kind)%setChecked(.true.)
        call editor%source%clear()
        editor%source_variants=pack(editor%sources(2,:),editor%sources(1,:)==kind)
        do variant=1,size(editor%source_variants)
            call editor%source%addItem(single_patch_name(kind,editor%source_variants(variant),editor%catalog))
        end do
        variant=findloc(editor%source_variants,active_patch_id(kind,editor%catalog),dim=1)
        call editor%source%setCurrentIndex(max(0,variant-1))
        editor%kind=kind
        call source_changed(editor)
    end subroutine update_geometry

    function copy_patch_name(source,catalog) result(name)
        character(*),intent(in) :: source
        type(studio_patch_catalog),intent(in),optional :: catalog
        character(:),allocatable :: name
        character(24) :: number
        integer :: serial,rank,variant

        name=source//' copy'
        serial=1
        candidate: do
            do rank=1,size(geometry_names)
                do variant=1,single_patch_count(rank,catalog)
                    if(single_patch_name(rank,variant,catalog)/=name)cycle
                    serial=serial+1
                    write(number,'(i0)')serial
                    name=source//' copy '//trim(number)
                    cycle candidate
                end do
            end do
            return
        end do candidate
    end function copy_patch_name

    subroutine geometry_changed(kind,data)
        integer, intent(in) :: kind
        class(*), intent(inout), optional :: data

        select type(editor=>data)
        type is(patch_creator)
            call update_geometry(editor,kind)
        end select
    end subroutine geometry_changed

    subroutine source_changed(data)
        class(*), intent(inout), optional :: data

        logical :: suggest
        select type(editor=>data)
        type is(patch_creator)
            if(editor%kind==0)return
            suggest=.true.
            if(allocated(editor%suggested_name))suggest=editor%name%text()==editor%suggested_name
            editor%suggested_name=copy_patch_name(editor%source%currentText(),editor%catalog)
            if(suggest)call editor%name%setText(editor%suggested_name)
            call publish_window_status(editor%dialog,'',blocking=.true.)
        end select
    end subroutine source_changed

    subroutine name_changed(data)
        class(*), intent(inout), optional :: data

        select type(editor=>data)
        type is(patch_creator)
            if(size(editor%source_variants)>0)call publish_window_status(editor%dialog,'',blocking=.true.)
        end select
    end subroutine name_changed

    subroutine add_patch(data)
        class(*), intent(inout), optional :: data
        character(len=:), allocatable :: error
        integer :: kind,source,variant,axis
        real(c_double) :: offset(3)

        select type(editor=>data)
        type is(patch_creator)
            kind=editor%kind
            source=editor%source%currentIndex()+1
            if(source<1.or.source>size(editor%source_variants))return
            source=editor%source_variants(source)
            offset=[(editor%offset(axis)%value(),axis=1,size(editor%offset))]
            call add_single_patch(kind,source,editor%name%text(),variant,error, &
                editor%frame%vector_to_world(model_length(offset,editor%model_unit,editor%display_unit)),catalog=editor%catalog)
            if (variant==0) then
                if (len(error)==0) error='Could not add the patch.'
                call publish_window_status(editor%dialog,error,warning=.true.,blocking=.true.)
                call editor%name%setFocus()
                return
            end if
            editor%copied_source=source
            call editor%dialog%accept()
        end select
    end subroutine add_patch

    subroutine cancel_patch(data)
        class(*), intent(inout), optional :: data

        select type(editor=>data)
        type is(patch_creator)
            call editor%dialog%reject()
        end select
    end subroutine cancel_patch

end module studio_create_patch
