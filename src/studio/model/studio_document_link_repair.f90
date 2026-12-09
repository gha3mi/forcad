! Staging and publication of linked-source repair are independent of the UI draft.
module studio_document_link_repair
    use, intrinsic :: iso_fortran_env, only: int64
    use studio_document, only: studio_document_t,document_patch_in_assembly
    use studio_selection, only: selection_target_t
    use studio_forcad, only: studio_native_patch
    use studio_edit_history, only: document_undo_stamp
    use studio_multipatch_collection, only: count_multipatches
    use studio_linked_construction, only: link_replacement_plan,preview_link_replacement,apply_link_replacement
    implicit none(type,external)
    private
    public :: document_link_repair,stage_document_link_repair,apply_document_link_repair

    type :: document_link_repair
        private
        type(link_replacement_plan) :: replacement
        integer(int64) :: revision=0_int64,stamp=0_int64
        logical :: ready=.false.
    end type document_link_repair

contains
    subroutine stage_document_link_repair(document,kind,id,slots,replacements,repair,candidate,error)
        type(studio_document_t),intent(inout) :: document
        integer,intent(in) :: kind,id,slots(:)
        type(selection_target_t),intent(in) :: replacements(:)
        type(document_link_repair),intent(out) :: repair
        type(studio_native_patch),intent(out) :: candidate
        character(:),allocatable,intent(out) :: error

        if(document_patch_in_assembly(document,kind,id))then
            error='This result belongs to an assembly. Replace its source with an assembly-aware transaction.'
            return
        end if
        call preview_link_replacement(document%patches,kind,id,slots,replacements,repair%replacement,candidate,error)
        if(len(error)>0)return
        repair%revision=document%document_revision
        repair%stamp=document_undo_stamp(document)
        repair%ready=.true.
    end subroutine stage_document_link_repair

    subroutine apply_document_link_repair(document,repair,error)
        type(studio_document_t),intent(inout) :: document
        type(document_link_repair),intent(in) :: repair
        character(:),allocatable,intent(out) :: error
        integer,allocatable :: protected(:,:)
        integer :: i,total,n

        error='The project changed. Preview the source replacement again.'
        if(.not.repair%ready.or.repair%revision/=document%document_revision)return
        if(repair%stamp/=document_undo_stamp(document))return
        total=0
        do i=1,count_multipatches(document%multipatches)
            associate(group=>document%multipatches%groups(i)%definition)
                if(allocated(group%members))total=total+size(group%members)
            end associate
        end do
        allocate(protected(2,total))
        total=0
        do i=1,count_multipatches(document%multipatches)
            associate(group=>document%multipatches%groups(i)%definition)
                if(.not.allocated(group%members))cycle
                n=size(group%members)
                protected(1,total+1:total+n)=group%kind
                protected(2,total+1:total+n)=group%members
                total=total+n
            end associate
        end do
        call apply_link_replacement(document%patches,repair%replacement,protected,error)
    end subroutine apply_document_link_repair

end module studio_document_link_repair
