! A document owns the solver data. A display owns only the selected scalar
! and optional displacement, in the existing mesh's local point order.
module forcad_studio_fields
    use, intrinsic :: iso_fortran_env, only: int64
    use forcad_core, only: rk,analysis_data,multipatch_curve,multipatch_surface,multipatch_volume
    use forcad_studio_patch, only: studio_patch_catalog
    use forcad_studio_patch_groups, only: multipatch_collection,count_multipatches
    use forcad_studio_mesh, only: studio_mesh_t
    use forcad_studio_selection, only: selection_target_t
    implicit none(type, external)
    private

    type :: field_part
        integer, allocatable :: nodes(:)
        real(rk), allocatable :: sampled(:,:), shifts(:,:)
        real(rk), allocatable :: values(:), displacement(:,:)
        real(rk) :: lower(3)=0, upper(3)=0
    end type

    type, public :: field_view_t
        type(selection_target_t) :: target
        integer :: mesh=0, component=0, colors(3,256)=0
        integer(int64) :: revision=0, mesh_revision=0, source_revision=0
        logical :: cell=.false., automatic=.true.
        real(rk) :: lower=0, upper=0, scale=1
        character(:), allocatable :: name, units, palette, deformation
        type(field_part), allocatable :: parts(:)
    contains
        procedure :: clear => clear_view
        procedure :: move_to => move_view
    end type

    type :: field_entry
        type(selection_target_t) :: target
        integer(int64) :: revision=-1, set_stamp=0
        type(analysis_data) :: data
    end type

    ! Move just the modified record through the normal document history.
    ! Neither the mesh nor unrelated fields are copied on an edit.
    type, public :: field_edit
        integer :: index=0
        integer(int64) :: stamp=0, previous_set_stamp=0
        logical :: field=.false., series=.false.
        character(:), allocatable :: name, rename
        type(analysis_data) :: saved
        type(field_edit), allocatable :: next
    end type

    type, public :: field_store
        integer :: simulation_policy=0
        type(field_entry), allocatable :: entries(:)
        type(field_edit), allocatable :: history
    contains
        procedure :: count => entry_count
        procedure :: find
        procedure :: append
        procedure :: stamp
        procedure :: undo
        procedure :: apply
        procedure :: record
        procedure :: clear_history
        procedure :: move_to
    end type
    public :: empty_like,initialize_analysis

contains

    subroutine clear_view(self)
        class(field_view_t), intent(out) :: self
        self%mesh=0
    end subroutine

    subroutine move_view(self,other)
        class(field_view_t), intent(inout) :: self
        type(field_view_t), intent(out) :: other
        call move_alloc(self%parts,other%parts)
        other%target=self%target
        other%mesh=self%mesh
        other%component=self%component
        other%colors=self%colors
        other%revision=self%revision
        other%source_revision=self%source_revision
        other%mesh_revision=self%mesh_revision
        other%cell=self%cell
        other%automatic=self%automatic
        other%lower=self%lower
        other%upper=self%upper
        other%scale=self%scale
        if(allocated(self%name))other%name=self%name
        if(allocated(self%units))other%units=self%units
        if(allocated(self%palette))other%palette=self%palette
        if(allocated(self%deformation))other%deformation=self%deformation
        self%mesh=0
    end subroutine

    integer function entry_count(self) result(n)
        class(field_store), intent(in) :: self
        n=0
        if(allocated(self%entries))n=size(self%entries)
    end function

    integer function find(self,item,revision) result(index)
        class(field_store), intent(in) :: self
        type(selection_target_t), intent(in) :: item
        integer(int64), intent(in) :: revision

        do index=self%count(),1,-1
            associate(entry=>self%entries(index))
                if(entry%revision/=revision)cycle
                if(entry%target%category==item%category.and.entry%target%id==item%id.and.entry%target%rank==item%rank)return
            end associate
        end do
        index=0
    end function

    subroutine append(self,item,revision,data)
        class(field_store), intent(inout) :: self
        type(selection_target_t), intent(in) :: item
        integer(int64), intent(in) :: revision
        type(analysis_data), intent(inout) :: data
        type(field_entry), allocatable :: expanded(:)
        integer :: i,n

        n=self%count()+1
        allocate(expanded(n))
        do i=1,n-1
            expanded(i)%target=self%entries(i)%target
            expanded(i)%revision=self%entries(i)%revision
            expanded(i)%set_stamp=self%entries(i)%set_stamp
            call self%entries(i)%data%move_to(expanded(i)%data)
        end do
        expanded(n)%target=item
        expanded(n)%revision=revision
        call data%move_to(expanded(n)%data)
        call move_alloc(expanded,self%entries)
    end subroutine

    subroutine move_to(self,destination)
        class(field_store), intent(inout) :: self
        type(field_store), intent(out) :: destination
        destination%simulation_policy=self%simulation_policy
        self%simulation_policy=0
        call move_alloc(self%entries,destination%entries)
        call move_alloc(self%history,destination%history)
    end subroutine

    ! Use the same numbering on load and on first attachment. No point or
    ! connectivity data is stored in this catalog.
    subroutine initialize_analysis(item,patches,groups,meshes,data)
        type(selection_target_t), intent(in) :: item
        type(studio_patch_catalog), target, intent(in) :: patches
        type(multipatch_collection), intent(in) :: groups
        type(studio_mesh_t), allocatable, intent(in) :: meshes(:)
        type(analysis_data), intent(out) :: data

        if(item%is_mesh())then
            if(.not.allocated(meshes))return
            if(item%id>size(meshes))return
            associate(grid=>meshes(item%id))
                call data%initialize(grid%kind,grid%nodes,grid%elements)
            end associate
        else if(item%is_patch())then
            call patches%analysis(item%rank,item%id,data)
        else if(item%is_multipatch())then
            if(item%id>count_multipatches(groups))return
            if(.not.allocated(groups%groups(item%id)%native))return
            select type(owner=>groups%groups(item%id)%native)
            type is(multipatch_curve)
                call owner%analysis(data,shared=.true.)
            type is(multipatch_surface)
                call owner%analysis(data,shared=.true.)
            type is(multipatch_volume)
                call owner%analysis(data,shared=.true.)
            end select
        end if
    end subroutine

    subroutine empty_like(data,other)
        type(analysis_data), intent(in) :: data
        type(analysis_data), intent(out) :: other
        call other%initialize(data%rank(),data%entity_count('node'),data%entity_count('cell'), &
            data%entity_count('coefficient'),data%entity_count('element'))
    end subroutine

    integer(int64) function stamp(self) result(value)
        class(field_store), intent(in) :: self
        value=0
        if(allocated(self%history))value=self%history%stamp
    end function

    subroutine clear_history(self)
        class(field_store), intent(inout) :: self
        type(field_edit), allocatable :: top
        do while(allocated(self%history))
            call move_alloc(self%history,top)
            call move_alloc(top%next,self%history)
        end do
    end subroutine

    subroutine undo(self,edit)
        class(field_store), intent(inout) :: self
        type(field_edit), allocatable, intent(out) :: edit
        call move_alloc(self%history,edit)
        call move_alloc(edit%next,self%history)
        call invert(self%entries(edit%index)%data,edit)
        if(.not.edit%field)self%entries(edit%index)%set_stamp=edit%previous_set_stamp
    end subroutine

    subroutine apply(self,edit)
        class(field_store), intent(inout) :: self
        type(field_edit), allocatable, intent(inout) :: edit
        call invert(self%entries(edit%index)%data,edit)
        call self%record(edit)
    end subroutine

    ! Stamps follow the named inputs, independently of field edits, view
    ! settings and other targets. The old stamp travels with the Undo delta.
    subroutine record(self,edit)
        class(field_store), intent(inout) :: self
        type(field_edit), allocatable, intent(inout) :: edit
        if(.not.edit%field)then
            edit%previous_set_stamp=self%entries(edit%index)%set_stamp
            self%entries(edit%index)%set_stamp=edit%stamp
        end if
        call move_alloc(self%history,edit%next)
        call move_alloc(edit,self%history)
    end subroutine

    ! Only validated edits reach this point. Applying the same delta twice
    ! restores the previous record, including the absence of a record.
    subroutine invert(data,edit)
        type(analysis_data), intent(inout) :: data
        type(field_edit), intent(inout) :: edit
        type(analysis_data) :: previous
        character(:), allocatable :: old
        integer :: i

        if(edit%series)then
            ! Exchange complete histories by ownership. Preserve even a static
            ! field promoted into the recording, so Undo returns its old values.
            do while(data%set_count()>0)
                old=data%set_name(1)
                call data%move_set(old,edit%saved)
            end do
            i=1
            do while(i<=data%field_count())
                old=data%field_name(i)
                if(data%is_transient(i).or.edit%saved%field_id(old)>0)then
                    i=i+1
                else
                    call data%move_field(old,edit%saved)
                end if
            end do
            call data%move_to(previous)
            call edit%saved%move_to(data)
            call previous%move_to(edit%saved)
            return
        end if
        if(allocated(edit%rename))then
            if(edit%field)then
                call data%rename_field(edit%name,edit%rename)
            else
                call data%rename_set(edit%name,edit%rename)
            end if
            old=edit%name
            edit%name=edit%rename
            edit%rename=old
            return
        end if
        call empty_like(data,previous)
        if(edit%field)then
            if(data%field_id(edit%name)>0)call data%move_field(edit%name,previous)
            if(edit%saved%field_count()>0)call edit%saved%move_field(edit%name,data)
        else
            if(data%set_id(edit%name)>0)call data%move_set(edit%name,previous)
            if(edit%saved%set_count()>0)call edit%saved%move_set(edit%name,data)
        end if
        call previous%move_to(edit%saved)
    end subroutine
end module forcad_studio_fields
