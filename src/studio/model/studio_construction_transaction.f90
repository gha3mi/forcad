! Publish a reviewed construction without requiring a viewport or Assistant session.
module studio_construction_transaction
    use studio_document, only: studio_document_t
    use studio_document_link_repair, only: document_link_repair,stage_document_link_repair,apply_document_link_repair
    use studio_selection, only: selection_target_t
    use studio_presentation_text, only: integer_text
    use studio_forcad, only: studio_native_patch,multipatch_join
    use studio_edit_history, only: document_undo_stamp
    use studio_construction_draft, only: construction_draft,prepare_single_draft
    use studio_multipatch_collection, only: publish_constructed_assembly,publish_assembly_extension
    use studio_single_patch, only: publish_native_patches,single_patch_name
    use studio_linked_construction, only: linked_recipe_status,linked_current
    implicit none(type, external)
    private
    public :: publish_construction_draft,prepare_repair_draft
    public :: document_link_repair,stage_document_link_repair,apply_document_link_repair

contains

    subroutine prepare_repair_draft(document,kind,id,slots,replacements,draft,error)
        type(studio_document_t),intent(inout) :: document
        integer,intent(in) :: kind,id,slots(:)
        type(selection_target_t),intent(in) :: replacements(:)
        type(construction_draft),allocatable,intent(out) :: draft
        character(:),allocatable,intent(out) :: error
        type(document_link_repair),allocatable :: repair
        type(studio_native_patch) :: candidate
        integer :: i

        allocate(repair)
        call stage_document_link_repair(document,kind,id,slots,replacements,repair,candidate,error)
        if(len(error)>0)return
        call prepare_single_draft(draft,candidate,single_patch_name(kind,id,catalog=document%patches), &
            0,multipatch_join(),error)
        if(len(error)>0)return
        draft%summary='Rebuild '//draft%summary//' · '
        do i=1,min(3,size(slots))
            if(i>1)draft%summary=draft%summary//'; '
            draft%summary=draft%summary//'source '//integer_text(slots(i))//' becomes '// &
                single_patch_name(replacements(i)%rank,replacements(i)%id,catalog=document%patches)
        end do
        if(size(slots)>3)draft%summary=draft%summary//'; +'//integer_text(size(slots)-3)//' more'
        draft%repaired_id=id
        call move_alloc(repair,draft%repair)
    end subroutine prepare_repair_draft

    subroutine publish_construction_draft(document,draft,group,kind,id,error)
        type(studio_document_t),intent(inout) :: document
        type(construction_draft),intent(in) :: draft
        integer,intent(out) :: group,kind,id
        character(:),allocatable,intent(out) :: error

        group=0
        kind=0
        id=0
        error='The construction preview changed. Preview the intended design again before Apply.'
        if(draft%stamp/=document_undo_stamp(document))return
        error=draft%summary
        if(.not.draft%ready)return
        if(allocated(draft%repair))then
            call apply_document_link_repair(document,draft%repair,error)
            if(len(error)==0)then
                kind=draft%kind
                id=draft%repaired_id
            end if
        else if(draft%extension_group>0)then
            group=draft%extension_group
            if(allocated(draft%link%profiles))then
                call publish_assembly_extension(document%multipatches,group,draft%patches,draft%names,draft%extension_join, &
                    id,error,document%patches,document%meshes,link=draft%link)
            else
                call publish_assembly_extension(document%multipatches,group,draft%patches,draft%names,draft%extension_join, &
                    id,error,document%patches,document%meshes)
            end if
            if(len(error)==0)kind=3
        else if(len(draft%assembly)>0)then
            call publish_constructed_assembly(document%multipatches,draft%assembly,draft%patches,draft%names,draft%joins, &
                group,error,catalog=document%patches)
            if(len(error)==0)kind=draft%kind
        else if(allocated(draft%link%profiles))then
            error='A linked source changed. Preview the construction again before Apply.'
            if(linked_recipe_status(document%patches,draft%link)/=linked_current)return
            call publish_native_patches(draft%patches,draft%names,kind,id,error,operation='linked construction', &
                catalog=document%patches,link=draft%link)
        else
            call publish_native_patches(draft%patches,draft%names,kind,id,error,operation='construction',catalog=document%patches)
        end if
    end subroutine publish_construction_draft

end module studio_construction_transaction
