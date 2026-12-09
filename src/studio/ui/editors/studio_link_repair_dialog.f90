module studio_link_repair_dialog
    use qt, only: QComboBox,QDialog,QDialogButtonBox,QDialogButtonBox_AcceptRole,QDialogButtonBox_Cancel, &
        QDialog_Accepted,QFormLayout,QLabel,QPushButton,QScrollArea,QVBoxLayout,QWidget,Qt_PlainText
    use studio_document, only: studio_document_t,document_patch_in_assembly
    use studio_selection, only: selection_target_t,selection_patch
    use studio_linked_construction, only: linked_recipe_t,linked_recipe_status,linked_missing,linked_source_rank
    use studio_single_patch, only: single_patch_link,single_patch_lineage,single_patch_count,single_patch_name
    use studio_scene, only: project_patch_exists
    use studio_presentation_text, only: integer_text
    use studio_theme, only: studio_style_primary
    use studio_status_hints, only: publish_window_status
    implicit none(type,external)
    private
    public :: can_replace_link_source,choose_link_replacements

    type :: repair_options
        integer :: rank=0
        integer,allocatable :: ids(:)
    end type repair_options

contains

    logical function can_replace_link_source(document,target) result(available)
        type(studio_document_t),intent(in) :: document
        type(selection_target_t),intent(in) :: target
        type(linked_recipe_t) :: recipe

        available=.false.
        if(target%category/=selection_patch.or.target%part/=0)return
        if(target%rank<1.or.target%rank>3.or.target%id<1)return
        if(document_patch_in_assembly(document,target%rank,target%id))return
        call single_patch_link(document%patches,target%rank,target%id,recipe)
        if(.not.allocated(recipe%profiles))return
        available=linked_recipe_status(document%patches,recipe)>=linked_missing
    end function can_replace_link_source

    subroutine choose_link_replacements(parent,document,target,slots,replacements)
        class(QWidget),intent(in) :: parent
        type(studio_document_t),intent(in) :: document
        type(selection_target_t),intent(in) :: target
        integer,allocatable,intent(out) :: slots(:)
        type(selection_target_t),allocatable,intent(out) :: replacements(:)
        type(QDialog),target :: dialog
        type(QVBoxLayout) :: layout
        type(QFormLayout) :: form
        type(QScrollArea) :: scroll
        type(QWidget) :: page
        type(QLabel) :: title,description
        type(QDialogButtonBox) :: buttons
        type(QPushButton) :: preview
        type(linked_recipe_t) :: recipe
        type(QComboBox),allocatable :: fields(:)
        integer,allocatable :: picked(:)
        type(repair_options),allocatable :: options(:)
        integer :: i,j,rank,available
        logical :: ready

        if(.not.can_replace_link_source(document,target))return
        call single_patch_link(document%patches,target%rank,target%id,recipe)
        slots=pack([(i,i=1,size(recipe%profiles))],[(source_missing(document,recipe,i),i=1,size(recipe%profiles))])
        if(size(slots)==0)return
        allocate(fields(size(slots)),picked(size(slots)),options(size(slots)))
        dialog=QDialog(parent)
        call dialog%setObjectName('studioLinkRepairDialog')
        call dialog%setWindowTitle('Replace linked sources')
        call dialog%setMinimumWidth(440)
        layout=QVBoxLayout(dialog)
        title=QLabel(single_patch_name(target%rank,target%id,document%patches),dialog)
        call title%setObjectName('studioDialogTitle')
        call title%setTextFormat(Qt_PlainText)
        call title%setWordWrap(.true.)
        call layout%addWidget(title)
        description=QLabel('Choose each replacement whole profile. Preview first; nothing changes until Apply.',dialog)
        call description%setWordWrap(.true.)
        call layout%addWidget(description)
        page=QWidget(dialog)
        form=QFormLayout(page)
        ready=.true.
        do i=1,size(slots)
            rank=linked_source_rank(recipe%operation,target%rank,slots(i))
            available=single_patch_count(rank,catalog=document%patches)
            options(i)%rank=rank
            options(i)%ids=pack([(j,j=1,available)], &
                [(project_patch_exists(document%show_templates,rank,j,patches=document%patches),j=1,available)])
            ready=ready.and.size(options(i)%ids)>0
            fields(i)=QComboBox(page)
            call fields(i)%setObjectName('studioLinkSource'//integer_text(slots(i)))
            call fields(i)%setAccessibleName('Replacement for source '//integer_text(slots(i)))
            call fields(i)%addItem('Choose a profile…')
            do j=1,size(options(i)%ids)
                call fields(i)%addItem(single_patch_name(rank,options(i)%ids(j),document%patches)//' · #'// &
                    integer_text(options(i)%ids(j)))
            end do
            call form%addRow('Source '//integer_text(slots(i)),fields(i))
        end do
        scroll=QScrollArea(dialog)
        call scroll%setWidgetResizable(.true.)
        call scroll%setWidget(page)
        call layout%addWidget(scroll)
        if(.not.ready)call description%setText('No whole profile of the required dimension exists. Create one, then try again.')
        buttons=QDialogButtonBox(QDialogButtonBox_Cancel,dialog)
        preview=buttons%addButton('Preview rebuild',QDialogButtonBox_AcceptRole)
        call preview%setObjectName('studioLinkRepairPreview')
        call preview%setEnabled(ready)
        call studio_style_primary(preview)
        call buttons%accepted%connect(accept_dialog,dialog)
        call buttons%rejected%connect(reject_dialog,dialog)
        call layout%addWidget(buttons)
        call fields(1)%setFocus()
        do while(dialog%exec()==QDialog_Accepted)
            do i=1,size(slots)
                picked(i)=fields(i)%currentIndex()
            end do
            if(all(picked>=1).and.all([(picked(i)<=size(options(i)%ids),i=1,size(slots))]))then
                allocate(replacements(size(slots)))
                do i=1,size(slots)
                    replacements(i)=selection_target_t(selection_patch,options(i)%ids(picked(i)),options(i)%rank)
                end do
                exit
            end if
            call publish_window_status(dialog,'Choose a whole profile for every marked source.',warning=.true.,blocking=.true.)
        end do
        call dialog%delete()
    end subroutine choose_link_replacements

    logical function source_missing(document,recipe,slot) result(missing)
        type(studio_document_t),intent(in) :: document
        type(linked_recipe_t),intent(in) :: recipe
        integer,intent(in) :: slot

        associate(profile=>recipe%profiles(slot))
            missing=single_patch_lineage(document%patches,profile%target%rank,profile%target%id)/=profile%lineage
        end associate
    end function source_missing

    subroutine accept_dialog(data)
        class(*),intent(inout),optional :: data
        select type(data)
        type is(QDialog)
            call data%accept()
        end select
    end subroutine accept_dialog

    subroutine reject_dialog(data)
        class(*),intent(inout),optional :: data
        select type(data)
        type is(QDialog)
            call data%reject()
        end select
    end subroutine reject_dialog
end module studio_link_repair_dialog
