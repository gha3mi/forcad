! Follow recorded model relationships without evaluating or changing geometry.
module studio_link_report
    use, intrinsic :: iso_fortran_env, only: int64
    use studio_document, only: studio_document_t
    use studio_single_patch, only: single_patch_count,single_patch_lineage,single_patch_revision,single_patch_link, &
        single_patch_name,read_patch_link_health
    use studio_linked_construction, only: linked_recipe_t, &
        linked_current,linked_changed,linked_missing,linked_replaced
    use studio_forcad, only: extrude_operation,loft_operation,sweep_operation,revolve_operation
    use studio_link_recipe_types, only: section_operation,linked_waiting,patch_link_health,patch_link_health_cache, &
        joined_face_operation,matched_loft_operation
    use studio_scene, only: project_patch_exists
    use studio_selection, only: selection_target_t,selection_patch
    use studio_presentation_text, only: without_nul
    implicit none(type,external)
    private
    public :: studio_link_row,scan_patch_links,link_state_label,link_operation_label
    public :: linked_current

    type :: studio_link_row
        type(selection_target_t) :: target,blocker
        integer :: blocker_slot=0
        integer(int64) :: lineage=0_int64
        integer :: slot=0,operation=0,state=linked_current
        logical :: source=.false.
        character(:),allocatable :: name,blocker_name
    end type studio_link_row

contains

    subroutine scan_patch_links(document,kind,id,offset,rows,total,used)
        type(studio_document_t),intent(in) :: document
        integer,intent(in) :: kind,id,offset
        type(studio_link_row),intent(out) :: rows(:)
        integer,intent(out) :: total,used
        type(linked_recipe_t) :: recipe
        type(patch_link_health) :: health
        type(patch_link_health_cache) :: provenance
        integer :: i,j,rank,source_id,state,next_kind
        integer(int64) :: selected,lineage,current

        total=0
        used=0
        if(kind<1.or.kind>3)return
        if(.not.project_patch_exists(document%show_templates,kind,id,patches=document%patches))return
        selected=single_patch_lineage(document%patches,kind,id)
        if(selected<=0_int64)return
        call single_patch_link(document%patches,kind,id,recipe)
        if(allocated(recipe%profiles))then
            do i=1,size(recipe%profiles)
                rank=recipe%profiles(i)%target%rank
                source_id=recipe%profiles(i)%target%id
                if(rank<1.or.rank>3)cycle
                lineage=recipe%profiles(i)%lineage
                current=single_patch_lineage(document%patches,rank,source_id)
                state=linked_current
                if(current<=0_int64)then
                    state=linked_missing
                else if(current/=lineage)then
                    state=linked_replaced
                else if(single_patch_revision(rank,source_id,document%patches)/=recipe%profiles(i)%revision)then
                    state=linked_changed
                end if
                if(state==linked_missing.or.state==linked_replaced)then
                    call add(rank,0,0_int64,i,recipe%operation,state,.true.)
                else
                    call read_patch_link_health(document%patches,rank,source_id,provenance,health)
                    if(health%state/=linked_current)state=linked_waiting
                    call add(rank,source_id,lineage,i,recipe%operation,state,.true.,health)
                end if
            end do
        end if

        ! Inspect the actual reference identity, independent of result rank.
        do next_kind=1,3
            do i=1,single_patch_count(next_kind,document%patches)
                if(.not.project_patch_exists(document%show_templates,next_kind,i,patches=document%patches))cycle
                call single_patch_link(document%patches,next_kind,i,recipe)
                if(.not.allocated(recipe%profiles))cycle
                do j=1,size(recipe%profiles)
                    associate(profile=>recipe%profiles(j))
                        if(profile%target%rank/=kind.or.profile%target%id/=id.or.profile%lineage/=selected)cycle
                    end associate
                    lineage=single_patch_lineage(document%patches,next_kind,i)
                    if(lineage<=0_int64)cycle
                    call read_patch_link_health(document%patches,next_kind,i,provenance,health)
                    state=health%state
                    if(state/=linked_current.and.(health%kind/=next_kind.or.health%id/=i))state=linked_waiting
                    call add(next_kind,i,lineage,j,recipe%operation,state,.false.,health)
                end do
            end do
        end do
    contains
        subroutine add(rank,patch,lineage,slot,operation,state,source,health)
            integer,intent(in) :: rank,patch,slot,operation,state
            integer(int64),intent(in) :: lineage
            logical,intent(in) :: source
            type(patch_link_health),optional,intent(in) :: health

            if(total==huge(total))return
            total=total+1
            if(total<=offset.or.used>=size(rows))return
            used=used+1
            rows(used)%target=selection_target_t(selection_patch,patch,rank)
            rows(used)%lineage=lineage
            rows(used)%slot=slot
            rows(used)%operation=operation
            rows(used)%state=state
            rows(used)%source=source
            rows(used)%name=''
            if(patch>0)rows(used)%name=without_nul(single_patch_name(rank,patch,document%patches))
            if(state/=linked_waiting.or..not.present(health))return
            if(.not.project_patch_exists(document%show_templates,health%kind,health%id,patches=document%patches))return
            rows(used)%blocker=selection_target_t(selection_patch,health%id,health%kind)
            rows(used)%blocker_slot=health%slot
            rows(used)%blocker_name=without_nul(single_patch_name(health%kind,health%id,document%patches))
        end subroutine add
    end subroutine scan_patch_links

    pure function link_state_label(state) result(label)
        integer,intent(in) :: state
        character(:),allocatable :: label
        select case(state)
        case(linked_current)
            label='current'
        case(linked_changed)
            label='changed'
        case(linked_missing)
            label='missing'
        case(linked_replaced)
            label='replaced'
        case(linked_waiting)
            label='waiting on an upstream source'
        case default
            label='unavailable'
        end select
    end function link_state_label

    pure function link_operation_label(operation) result(label)
        integer,intent(in) :: operation
        character(:),allocatable :: label
        select case(operation)
        case(extrude_operation)
            label='Extrusion'
        case(loft_operation,matched_loft_operation)
            label='Loft'
        case(sweep_operation)
            label='Sweep'
        case(revolve_operation)
            label='Revolve'
        case(section_operation)
            label='Native section'
        case(joined_face_operation)
            label='Joined face extension'
        case default
            label='Construction'
        end select
    end function link_operation_label
end module studio_link_report
