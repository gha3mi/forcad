module forcad_studio_workspace_select
    use, intrinsic :: iso_fortran_env, only: int64

    use forcad_studio_patch_groups, only: count_multipatches, multipatch_undo_stamp, multipatch_contains
    use qt, only: Qt_ControlModifier, Qt_ShiftModifier
    use forcad_studio_selection, only: selection_target_t, selection_patch, selection_assembly, selection_control, &
        selection_mesh, selection_replace, selection_add, selection_toggle, selection_set_t
    use forcad_studio_state, only: studio_t
    implicit none(type, external)
    private

    public :: selected_targets, selected_group, selected_mesh, workspace_selection_key, primary_workspace_target, pointer_selection_mode
    public :: patch_in_selection, assembly_member_in_selection, mesh_in_selection, mesh_cell_in_selection, control_in_selection
    public :: selection_measurement_targets, selection_mesh_records

contains

    !> The active selection can be implicit, explicit, or shared multipatch
    !! controls. Materialize only the requested page for Assistant inspection.
    subroutine selected_targets(s, items, offset, limit, total)
        type(studio_t), intent(in) :: s
        type(selection_target_t), allocatable, intent(out) :: items(:)
        integer, optional, intent(in) :: offset, limit
        integer, optional, intent(out) :: total
        type(selection_target_t) :: primary
        integer :: n, first, count, i
        logical :: shared

        n = 0
        shared = s%selected_multipatch > 0 .and. s%shared_controls%valid .and. s%selected_control > 0
        if (.not. s%home_active) then
            if (shared) then
                n = 1
                if (allocated(s%selected_shared_controls)) n = size(s%selected_shared_controls)
            else if (s%selection%is_set()) then
                n = s%selection%count()
            else
                primary = primary_workspace_target(s)
                if (primary%id > 0) n = 1
            end if
        end if
        if (present(total)) total = n
        first = 0
        if (present(offset)) first = max(0, min(offset, n))
        count = n - first
        if (present(limit)) count = max(0, min(limit, count))
        allocate(items(count))
        if (count == 0) return
        if (shared) then
            if (allocated(s%selected_shared_controls)) then
                do i = 1, count
                    call items(i)%shared_control(s%selected_multipatch, s%selected_shared_controls(first+i))
                end do
            else
                call items(1)%shared_control(s%selected_multipatch, s%selected_control)
            end if
        else if (s%selection%is_set()) then
            do i = 1, count
                items(i) = s%selection%at(first+i)
            end do
        else
            items(1) = primary
        end if
    end subroutine selected_targets

    function selection_mesh_records(s,targets) result(ids)
        type(studio_t), intent(in) :: s
        type(selection_target_t), intent(in), optional :: targets(:)
        integer, allocatable :: ids(:)
        logical, allocatable :: explicit_meshes(:), assemblies(:), patches(:)
        integer :: offsets(0:3),mesh_count,rank,i,matching
        logical :: has_assemblies

        mesh_count=s%document%mesh_count()
        if(mesh_count==0)then
            allocate(ids(0))
            return
        end if
        offsets(0)=0
        do rank=1,3
            offsets(rank)=offsets(rank-1)+s%document%patches%patch_count(rank)
        end do
        allocate(explicit_meshes(mesh_count),assemblies(count_multipatches(s%document%multipatches)),patches(offsets(3)),source=.false.)
        if(present(targets))then
            do i=1,size(targets)
                call mark_target(targets(i))
            end do
        else if(s%selection%is_set())then
            do i=1,s%selection%count()
                call mark_target(s%selection%at(i))
            end do
        else
            call mark_target(primary_workspace_target(s))
        end if
        has_assemblies=any(assemblies)
        allocate(ids(mesh_count))
        matching=0
        do i=1,mesh_count
            if(.not.explicit_meshes(i).and..not.source_selected(i))cycle
            if(.not.s%document%mesh_valid(i))cycle
            matching=matching+1
            ids(matching)=i
        end do
        ids=ids(:matching)

    contains
        subroutine mark_target(target)
            type(selection_target_t), intent(in) :: target
            integer :: id,dimension

            id=target%id
            if(id<1)return
            select case(target%category)
            case(selection_mesh)
                if(id<=size(explicit_meshes))explicit_meshes(id)=.true.
            case(selection_assembly)
                if(id<=size(assemblies))assemblies(id)=.true.
            case(selection_patch,selection_control)
                dimension=target%rank
                if(dimension<1.or.dimension>3)return
                if(id<=offsets(dimension)-offsets(dimension-1))patches(offsets(dimension-1)+id)=.true.
            case default
                continue
            end select
        end subroutine mark_target

        logical function source_selected(id) result(selected)
            integer, intent(in) :: id
            integer :: group,dimension,part,variant

            selected=.false.
            associate(mesh=>s%document%meshes(id))
                if(mesh%group>0.and.has_assemblies)then
                    group=s%document%mesh_source(id)
                    if(group>0)selected=assemblies(group)
                    if(selected)return
                end if
                dimension=mesh%kind
                if(dimension<1.or.dimension>3)return
                if(.not.allocated(mesh%parts))return
                if(size(mesh%parts)==0)return
                do part=1,size(mesh%parts)
                    variant=mesh%parts(part)%variant
                    if(variant<1.or.variant>offsets(dimension)-offsets(dimension-1))return
                    if(.not.patches(offsets(dimension-1)+variant))return
                end do
                selected=.true.
            end associate
        end function source_selected
    end function selection_mesh_records

    function selection_measurement_targets(s) result(targets)
        type(studio_t), intent(in) :: s
        type(selection_target_t), allocatable :: targets(:)

        if(s%selection%is_set())then
            call s%document%expand_patches(s%selection%items(),targets)
        else
            call s%document%expand_patches([primary_workspace_target(s)],targets)
        end if
    end function

    integer function pointer_selection_mode(modifiers) result(mode)
        integer, intent(in) :: modifiers

        mode=selection_replace
        if(iand(modifiers,Qt_ShiftModifier)/=0)mode=selection_add
        if(iand(modifiers,Qt_ControlModifier)/=0)mode=selection_toggle
    end function pointer_selection_mode

    function primary_workspace_target(s) result(target)
        type(studio_t), intent(in) :: s
        type(selection_target_t) :: target

        if(s%selection%is_set())then
            if(s%selection%count()>0)target=s%selection%at(s%selection%count())
            return
        end if
        if(selected_mesh(s)>0)then
            target=selection_target_t(selection_mesh,s%selected_mesh,part=s%mesh_cell(1),item=s%mesh_cell(2),feature=s%mesh_cell(3))
        else if(selected_group(s)>0)then
            target=selection_target_t(selection_assembly,s%selected_multipatch)
        else if(s%live_scene%valid)then
            if(s%selected_control>0)then
                target=selection_target_t(selection_control,s%live_scene%variant,s%entity_kind,item=s%selected_control)
            else
                target=selection_target_t(selection_patch,s%live_scene%variant,s%entity_kind)
            end if
        end if
    end function primary_workspace_target

    logical function patch_in_selection(s,rank,id,include_controls) result(selected)
        type(studio_t), intent(in) :: s
        integer, intent(in) :: rank,id
        logical, intent(in), optional :: include_controls
        integer :: i

        if(.not.s%selection%is_set())then
            selected=s%selected_multipatch==0.and.s%selected_mesh==0.and.s%live_scene%valid.and. &
                s%live_scene%dimension==rank.and.s%live_scene%variant==id
            return
        end if
        selected=.false.
        do i=1,s%selection%count()
            associate(target=>s%selection%at(i))
                if(target%rank/=rank.or.target%id/=id)cycle
                selected=target%category==selection_patch
                if(present(include_controls))selected=selected.or.(include_controls.and.target%category==selection_control)
                if(selected)return
            end associate
        end do
    end function patch_in_selection

    logical function assembly_member_in_selection(s,rank,id) result(selected)
        type(studio_t), intent(in) :: s
        integer, intent(in) :: rank,id
        integer :: i

        if(.not.s%selection%is_set())then
            selected=multipatch_contains(s%document%multipatches,s%selected_multipatch,rank,id)
            return
        end if
        selected=.false.
        do i=1,s%selection%count()
            associate(target=>s%selection%at(i))
                if(target%category/=selection_assembly)cycle
                selected=multipatch_contains(s%document%multipatches,target%id,rank,id)
                if(selected)return
            end associate
        end do
    end function assembly_member_in_selection

    logical function mesh_in_selection(s,id,whole_only) result(selected)
        logical,optional,intent(in) :: whole_only
        type(studio_t), intent(in) :: s
        integer, intent(in) :: id
        integer :: i
        logical :: whole

        whole=.false.
        if(present(whole_only))whole=whole_only

        if(.not.s%selection%is_set())then
            selected=id==s%selected_mesh
            if(whole)selected=selected.and.any(s%mesh_cell(:2)<=0)
            return
        end if
        selected=.false.
        do i=1,s%selection%count()
            associate(target=>s%selection%at(i))
                selected=target%category==selection_mesh.and.target%id==id
                if(whole)selected=selected.and.target%part==0.and.target%item==0
                if(selected)return
            end associate
        end do
    end function mesh_in_selection

    logical function mesh_cell_in_selection(s,id,part,cell) result(selected)
        type(studio_t), intent(in) :: s
        integer, intent(in) :: id,part,cell

        if(.not.s%selection%is_set())then
            selected=id==s%selected_mesh.and.part==s%mesh_cell(1).and.cell==s%mesh_cell(2)
        else
            selected=s%selection%contains(selection_target_t(selection_mesh,id,part=part,item=cell))
        end if
    end function mesh_cell_in_selection

    logical function control_in_selection(s,point) result(selected)
        type(studio_t), intent(in) :: s
        integer, intent(in) :: point

        if(.not.s%selection%is_set())then
            selected=point==s%selected_control
        else
            selected=s%selection%contains(selection_target_t(selection_control,s%live_scene%variant,s%entity_kind,item=point))
        end if
    end function control_in_selection

    integer function selected_group(s) result(index)
        type(studio_t), intent(in) :: s

        index=0
        if(.not.allocated(s%document%multipatches%groups))return
        if(s%selected_multipatch<1.or.s%selected_multipatch>size(s%document%multipatches%groups))return
        index=s%selected_multipatch
    end function selected_group

    integer function selected_mesh(s) result(index)
        type(studio_t), intent(in) :: s

        index=0
        if(s%selected_mesh>=1.and.s%selected_mesh<=s%document%mesh_count())index=s%selected_mesh
    end function selected_mesh

    function workspace_selection_key(s) result(key)
        type(studio_t), intent(in) :: s
        character(:), allocatable :: key
        character(120) :: numbers
        integer :: group,mesh,variant,i,first

        mesh=selected_mesh(s)
        group=selected_group(s)
        if(mesh>0)then
            associate(item=>s%document%meshes(mesh))
                write(numbers,'(i0,6(1x,i0),1x,l1)') mesh,item%kind,item%nodes,item%elements,item%samples, &
                    s%document%mesh_valid(mesh)
                key='mesh '//trim(numbers)//' '//item%name
                if(allocated(item%parts))then
                    if(size(item%parts)>0)then
                        call reserve_fields(2,size(item%parts))
                        write(key(first:),'(*(1x,i0))') (item%parts(i)%variant,item%parts(i)%revision,i=1,size(item%parts))
                    end if
                end if
            end associate
        else if(group>0)then
            associate(definition=>s%document%multipatches%groups(group)%definition)
                write(numbers,'(i0,2(1x,i0))') group,definition%kind,multipatch_undo_stamp(s%document%multipatches,catalog=s%document%patches)
                key='group '//trim(numbers)//' '//definition%name
                if(allocated(definition%members))then
                    if(size(definition%members)>0)then
                        call reserve_fields(2,size(definition%members))
                        write(key(first:),'(*(1x,i0))') (definition%members(i), &
                            s%document%patches%patch_revision(definition%kind,definition%members(i)), &
                            i=1,size(definition%members))
                    end if
                end if
            end associate
        else if(s%live_scene%valid)then
            variant=s%document%patches%active_id(s%entity_kind)
            write(numbers,'(i0,2(1x,i0))') s%entity_kind,variant,s%document%patches%patch_revision(s%entity_kind,variant)
            key='patch '//trim(numbers)
        else
            key='workspace'
        end if
        ! A different face, cell or subselection can have the same owning patch.
        if(s%selection%count()>0)then
            call reserve_fields(6,s%selection%count())
            associate(target=>s%selection%items())
                write(key(first:),'(" |",*(1x,i0))') (target(i)%category,target(i)%id,target(i)%rank, &
                    target(i)%part,target(i)%item,target(i)%feature,i=1,size(target))
            end associate
        end if
        key=trim(key)
    contains
        ! Reserve once per list. Appending each pair separately copies the whole prefix each time.
        subroutine reserve_fields(fields,n)
            integer,intent(in) :: fields,n
            character(:),allocatable :: buffer

            first=len_trim(key)+1
            allocate(character(first+1+fields*(range(0_int64)+3)*int(n,int64)) :: buffer)
            buffer(:first-1)=key
            call move_alloc(buffer,key)
        end subroutine
    end function workspace_selection_key

end module forcad_studio_workspace_select
