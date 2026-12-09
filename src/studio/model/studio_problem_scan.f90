! Read current model and cached validation only. Never sample or repair on inspection.
module studio_problem_scan
    use, intrinsic :: iso_fortran_env, only: int64
    use studio_document, only: studio_document_t,document_mesh_count,document_mesh_freshness, &
        mesh_freshness_label,mesh_freshness_hint,mesh_current
    use studio_multipatch_collection, only: count_multipatches,multipatch_validation_current,joined_extension_group
    use studio_single_patch, only: single_patch_count,single_patch_name,read_patch_link_health,read_joined_extension_source
    use studio_link_recipe_types, only: patch_link_health,patch_link_health_cache,linked_current,linked_changed
    use studio_scene, only: project_patch_exists
    use studio_selection, only: selection_target_t,selection_patch,selection_assembly,selection_mesh,pick_vertex,pick_edge,pick_face
    use studio_multipatch, only: multipatch_side_label
    use studio_presentation_text, only: integer_text,without_nul
    implicit none(type,external)
    private
    public :: studio_problem_t, scan_studio_problems, problem_interface_targets

    type :: studio_problem_t
        type(selection_target_t) :: target
        character(:),allocatable :: code,name,detail
        integer :: interface=0
        type(selection_target_t) :: boundaries(2)
    end type studio_problem_t

contains

    logical function problem_interface_targets(document,group,index,boundaries,label) result(found)
        type(studio_document_t),intent(in) :: document
        integer,intent(in) :: group,index
        type(selection_target_t),intent(out) :: boundaries(2)
        character(:),allocatable,optional,intent(out) :: label
        integer,parameter :: feature(3)=[pick_vertex,pick_edge,pick_face]
        integer :: rank,a,b,side_a,side_b

        found=.false.
        if(present(label))label=''
        if(group<1.or.group>count_multipatches(document%multipatches))return
        associate(item=>document%multipatches%groups(group))
            if(.not.allocated(item%definition%joins).or..not.allocated(item%definition%name))return
            if(index<1.or.index>size(item%definition%joins))return
            rank=item%definition%kind
            if(rank<1.or.rank>3)return
            associate(join=>item%definition%joins(index))
                a=join%patch_a
                b=join%patch_b
                side_a=join%side_a
                side_b=join%side_b
            end associate
            if(min(side_a,side_b)<1.or.max(side_a,side_b)>2*rank)return
            if(.not.project_patch_exists(document%show_templates,rank,a,patches=document%patches))return
            if(.not.project_patch_exists(document%show_templates,rank,b,patches=document%patches))return
            boundaries(1)=selection_target_t(selection_patch,a,rank,item=side_a,feature=feature(rank))
            boundaries(2)=selection_target_t(selection_patch,b,rank,item=side_b,feature=feature(rank))
            if(present(label))label=item%definition%name//' › Interface '//integer_text(index)//' · '// &
                single_patch_name(rank,a,document%patches)//' '//multipatch_side_label(rank,side_a)//' / '// &
                single_patch_name(rank,b,document%patches)//' '//multipatch_side_label(rank,side_b)
            found=.true.
        end associate
    end function problem_interface_targets

    subroutine scan_studio_problems(document,offset,rows,total,used,signature)
        type(studio_document_t),intent(in) :: document
        integer,intent(in) :: offset
        type(studio_problem_t),intent(out) :: rows(:)
        integer,intent(out) :: total,used
        integer(int64),intent(out),optional :: signature
        type(patch_link_health) :: health
        type(patch_link_health_cache) :: provenance
        character(:),allocatable :: detail
        integer :: group,rank,id,i,state,source,side
        logical :: specific

        total=0
        used=0
        if(present(signature))signature=13_int64
        do group=1,count_multipatches(document%multipatches)
            associate(item=>document%multipatches%groups(group))
                if(.not.allocated(item%definition%name).or..not.allocated(item%definition%members))cycle
                if(.not.multipatch_validation_current(document%multipatches,group,document%patches))then
                    call add(selection_target_t(selection_assembly,group),'assembly_check_needed',item%definition%name, &
                        'Validate the assembly to check its current joins.')
                    cycle
                end if
                specific=.false.
                if(allocated(item%validation%joins))then
                    do i=1,size(item%validation%joins)
                        associate(join=>item%validation%joins(i))
                            if(.not.join%recorded.or.join%valid.or..not.allocated(join%message))cycle
                            call add(selection_target_t(selection_assembly,group),'join_invalid',item%definition%name, &
                                'Interface '//integer_text(i)//': '//join%message,i)
                            specific=.true.
                        end associate
                    end do
                end if
                if(specific.or.item%validation%valid)cycle
                if(allocated(item%validation%message))then
                    call add(selection_target_t(selection_assembly,group),'assembly_invalid',item%definition%name, &
                        item%validation%message)
                end if
            end associate
        end do
        do rank=1,3
            do id=1,single_patch_count(rank,catalog=document%patches)
                if(.not.project_patch_exists(document%show_templates,rank,id,patches=document%patches))cycle
                call read_patch_link_health(document%patches,rank,id,provenance,health)
                if(health%state==linked_current)then
                    if(rank/=3)cycle
                    call read_joined_extension_source(document%patches,id,source,side)
                    if(source<=0)cycle
                    if(joined_extension_group(document%multipatches,source,side,id)>0)cycle
                    call add(selection_target_t(selection_patch,id,rank),'link_seam_missing', &
                        single_patch_name(rank,id,document%patches),'Restore the original joined extension seam before editing.')
                    cycle
                end if
                if(health%kind/=rank.or.health%id/=id)then
                    detail='Check the upstream sources in Trace Links.'
                    if(project_patch_exists(document%show_templates,health%kind,health%id,patches=document%patches))then
                        detail='Check source '//integer_text(health%slot)//' of '// &
                            single_patch_name(health%kind,health%id,document%patches)//' in Trace Links.'
                    end if
                    call add(selection_target_t(selection_patch,id,rank),'link_upstream_pending', &
                        single_patch_name(rank,id,document%patches),detail)
                else if(health%state==linked_changed)then
                    call add(selection_target_t(selection_patch,id,rank),'link_rebuild_needed', &
                        single_patch_name(rank,id,document%patches),'A source changed, but this linked result did not rebuild.')
                else
                    call add(selection_target_t(selection_patch,id,rank),'link_source_missing', &
                        single_patch_name(rank,id,document%patches),'A source is missing or replaced. Use Replace source.')
                end if
            end do
        end do
        do id=1,document_mesh_count(document)
            state=document_mesh_freshness(document,id)
            if(state==mesh_current)cycle
            associate(mesh=>document%meshes(id))
                if(.not.allocated(mesh%name))cycle
                call add(selection_target_t(selection_mesh,id),'mesh_stale',mesh%name, &
                    mesh_freshness_label(state)//': '//mesh_freshness_hint(state))
            end associate
        end do
    contains
        subroutine add(target,code,name,detail,join)
            type(selection_target_t),intent(in) :: target
            character(*),intent(in) :: code,name,detail
            integer,intent(in),optional :: join

            if(total>=huge(total))return
            total=total+1
            if(present(signature))then
                call mix(integer_text(target%category)//'/'//integer_text(target%rank)//'/'//integer_text(target%id))
                call mix(code)
                call mix(name)
                call mix(detail)
                if(present(join))call mix(integer_text(join))
            end if
            if(total<=offset.or.used>=size(rows))return
            used=used+1
            rows(used)%target=target
            rows(used)%code=code
            rows(used)%name=without_nul(name)
            rows(used)%detail=without_nul(detail)
            if(present(join))then
                rows(used)%interface=join
                if(.not.problem_interface_targets(document,target%id,join,rows(used)%boundaries))then
                    rows(used)%boundaries=selection_target_t()
                end if
            end if
        end subroutine add

        subroutine mix(value)
            character(*),intent(in) :: value
            integer :: c

            do c=1,len(value)
                signature=modulo(signature*65599_int64+int(iachar(value(c:c))+1,int64),2147483647_int64)
            end do
            signature=modulo(signature*65599_int64+1_int64,2147483647_int64)
        end subroutine mix
    end subroutine scan_studio_problems
end module studio_problem_scan
