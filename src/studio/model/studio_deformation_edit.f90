module studio_deformation_edit
    use, intrinsic :: iso_fortran_env, only: int64
    use forcad, only: rk,nurbs_control_lattice,nurbs_volume
    use studio_document, only: studio_document_t
    use studio_single_patch, only: copy_single_patch_geometry,single_patch_revision
    use studio_forcad, only: studio_native_patch,get_native_controls,replace_native_controls,sample_patch_geometry, &
        native_knot_axis,replace_native_knot_values
    use studio_multipatch_collection, only: commit_multipatch_patch_edits
    implicit none(type,external)
    private
    public :: deformation_edit,begin_deformation_edit,preview_deformation_edit,apply_deformation_edit

    public :: edit_lattice_structure,pin_geometry_control

    type :: deformation_member
        integer :: first,last
        integer(int64) :: revision
        real(rk), allocatable :: weights(:),wire(:,:)
    end type
    type :: deformation_edit
        real(rk), allocatable :: unchanged_handles(:,:),unchanged_weights(:)
        type(nurbs_control_lattice) :: lattice
        character(:),allocatable :: frame_name
        integer :: kind,assembly,resolution(3)
        integer, allocatable :: ids(:)
        type(deformation_member), allocatable :: members(:)
        type(studio_native_patch), allocatable :: candidates(:)
        logical :: samples_current=.false.
        real(rk), allocatable :: original(:,:),mapped(:,:)
        logical, allocatable :: movable(:),pinned(:)
    end type
contains

    subroutine begin_deformation_edit(document,kind,ids,assembly,edit,error,controls)
        type(studio_document_t), intent(in) :: document
        integer, intent(in) :: kind,ids(:),assembly
        type(deformation_edit), intent(out) :: edit
        character(:), allocatable, intent(out) :: error
        integer, optional, intent(in) :: controls(:,:) ! (patch ID, local control ID)
        type :: member_coordinates
            real(rk),allocatable :: points(:,:)
        end type
        type(member_coordinates),allocatable :: data(:)
        integer :: i,p,total,first,last,k

        error='Select a curve, surface, volume, or multipatch.'
        if(kind<1.or.kind>3.or.size(ids)==0)return
        edit%frame_name=document%frames%name_at(document%frames%active)
        edit%kind=kind
        edit%assembly=assembly
        edit%ids=ids
        allocate(edit%members(size(ids)),edit%candidates(size(ids)),data(size(ids)))
        total=0
        do i=1,size(ids)
            if(any(ids(:i-1)==ids(i)))return
            call copy_single_patch_geometry(kind,ids(i),edit%candidates(i)%geometry,catalog=document%patches)
            if(.not.allocated(edit%candidates(i)%geometry))return
            if(.not.get_native_controls(edit%candidates(i)%geometry,points=data(i)%points,weights=edit%members(i)%weights))return
            edit%members(i)%revision=single_patch_revision(kind,ids(i),catalog=document%patches)
            edit%members(i)%first=total+1
            if(size(edit%members(i)%weights)>huge(total)-total)return
            total=total+size(edit%members(i)%weights)
            edit%members(i)%last=total
        end do
        allocate(edit%original(total,3),edit%movable(total))
        allocate(edit%pinned(total),source=.false.)
        edit%movable=.not.present(controls)
        do i=1,size(ids)
            first=edit%members(i)%first
            last=edit%members(i)%last
            edit%original(first:last,:)=data(i)%points
            deallocate(data(i)%points)
        end do
        if(present(controls))then
            error='Select controls belonging to the active geometry.'
            if(size(controls,1)/=2)return
            do k=1,size(controls,2)
                p=findloc(ids,controls(1,k),dim=1)
                if(p==0)return
                if(controls(2,k)<1.or.controls(2,k)>size(edit%members(p)%weights))return
                edit%movable(edit%members(p)%first+controls(2,k)-1)=.true.
            end do
        end if
        edit%resolution=1
        edit%resolution(:kind)=merge(29,6,kind==1)
        call edit%lattice%fit(edit%original,error,movable=edit%movable,frame=document%frames%current())
        if(len(error)>0)return
        edit%unchanged_handles=edit%lattice%volume%get_Xc()
        edit%unchanged_weights=edit%lattice%volume%get_Wc()
        call preview_deformation_edit(edit,error)
    end subroutine

    subroutine edit_lattice_structure(edit,operation,axis,error,value,tolerance,upper)
        type(deformation_edit), intent(inout) :: edit
        character(*), intent(in) :: operation
        integer, intent(in) :: axis
        character(:), allocatable, intent(out) :: error
        real(rk), optional, intent(in) :: value,tolerance,upper
        type(nurbs_volume) :: candidate,previous
        real(rk), allocatable :: knots(:)
        real(rk) :: tol
        integer :: accepted,d
        type(native_knot_axis) :: axes(3)
        logical :: unchanged
        integer, allocatable :: removed(:)

        error='Choose U, V or W.'
        if(axis<1.or.axis>3)return
        unchanged=has_unchanged_handles(edit)
        candidate=edit%lattice%volume
        tol=1.0e-10_rk
        if(present(tolerance))tol=tolerance
        select case(operation)
        case('insert','remove')
            error='Choose an interior knot value.'
            if(.not.present(value))return
            knots=candidate%get_knot(axis)
            if(value<=knots(1).or.value>=knots(size(knots)))return
            if(operation=='insert')then
                call candidate%insert_knots(axis,[value],[1])
            else
                error='Select an existing interior knot to remove.'
                if(.not.any(knots==value))return
                call candidate%remove_knots(axis,[value],[1],removed,tol=tol)
                if(candidate%err%ok.and.all(removed==0))then
                    error='This knot cannot be removed within the specified tolerance.'
                    return
                end if
            end if
        case('move')
            error='Choose an interior stored knot and enter its new value.'
            if(.not.present(value).or..not.present(upper))return
            knots=candidate%get_knot(axis)
            if(value<=knots(1).or.value>=knots(size(knots)).or..not.any(knots==value))return
            error='The new knot must lie strictly between its neighboring knots.'
            if(upper<=maxval(knots,mask=knots<value).or.upper>=minval(knots,mask=knots>value))return
            do d=1,3
                axes(d)%knots=candidate%get_knot(d)
            end do
            where(knots==value)axes(axis)%knots=upper
            if(.not.replace_native_knot_values(candidate,axes,edit%lattice%volume%get_degree()))return
        case('elevate')
            call candidate%elevate_degree(axis,1)
        case('reduce')
            error='The degree is already zero on this axis.'
            if(candidate%get_degree(axis)==0)return
            call candidate%reduce_degree(axis,1,tol,accepted)
            if(candidate%err%ok.and.accepted==0)then
                error='The degree cannot be reduced within the specified tolerance.'
                return
            end if
        case('domain')
            error='Enter increasing bounds for the lattice domain.'
            if(.not.present(value).or..not.present(upper))return
            if(value>=upper)return
            candidate=edit%lattice%volume%reparameterize(axis,value,upper)
        case default
            error='Unknown lattice operation.'
            return
        end select
        if(.not.candidate%err%ok)then
            error='ForCAD rejected the '//operation//' operation. Check the knot multiplicity, degree or bounds.'
            return
        end if
        previous=edit%lattice%volume
        edit%lattice%volume=candidate
        call preview_deformation_edit(edit,error)
        if(len(error)>0)then
            edit%lattice%volume=previous
            return
        end if
        if(unchanged)then
            if(operation=='remove'.or.operation=='reduce')then
                do d=1,3
                    if(any(abs(edit%mapped(:,d)-edit%original(:,d))>32*spacing(maxval(abs(edit%unchanged_handles(:,d))))))then
                        unchanged=.false.
                    end if
                end do
            end if
            if(operation=='move')unchanged=all(edit%mapped==edit%original)
            if(unchanged)then
                edit%unchanged_handles=candidate%get_Xc()
                edit%unchanged_weights=candidate%get_Wc()
            end if
        end if
        if(.not.unchanged.and.allocated(edit%unchanged_handles))deallocate(edit%unchanged_handles,edit%unchanged_weights)
    end subroutine

    subroutine pin_geometry_control(edit,control,pinned)
        type(deformation_edit),intent(inout) :: edit
        integer,intent(in) :: control
        logical,intent(in) :: pinned
        integer :: i
        do i=1,size(edit%pinned)
            if(all(edit%original(i,:)==edit%original(control,:)))edit%pinned(i)=pinned
        end do
    end subroutine

    logical function has_unchanged_handles(edit) result(unchanged)
        type(deformation_edit),intent(in) :: edit
        real(rk),allocatable :: handles(:,:),weights(:)
        unchanged=.false.
        if(.not.allocated(edit%unchanged_handles))return
        handles=edit%lattice%volume%get_Xc()
        if(any(shape(handles)/=shape(edit%unchanged_handles)))return
        if(any(handles/=edit%unchanged_handles))return
        weights=edit%lattice%volume%get_Wc()
        if(size(weights)/=size(edit%unchanged_weights))return
        unchanged=all(weights==edit%unchanged_weights)
    end function

    subroutine preview_deformation_edit(edit,error)
        type(deformation_edit), intent(inout) :: edit
        character(:), allocatable, intent(out) :: error
        real(rk), allocatable :: points(:,:),samples(:,:),unused(:,:)
        integer :: i
        call edit%lattice%evaluate(points,error,edit%pinned)
        if(len(error)>0)return
        do i=1,size(edit%ids)
            associate(member=>edit%members(i),geometry=>edit%candidates(i)%geometry)
                if(edit%samples_current.and.allocated(edit%mapped).and.allocated(member%wire))then
                    if(all(points(member%first:member%last,:)==edit%mapped(member%first:member%last,:)))cycle
                end if
                if(.not.replace_native_controls(geometry,points(member%first:member%last,:),member%weights,.true.,.false.))then
                    edit%samples_current=.false.
                    error='ForCAD could not update the patch control net.'
                    return
                end if
                if(.not.sample_patch_geometry(geometry,edit%resolution,samples,unused))then
                    edit%samples_current=.false.
                    error='ForCAD could not sample the deformed patch.'
                    return
                end if
                if(allocated(member%wire))deallocate(member%wire)
                allocate(member%wire(size(samples,1),3),source=0.0_rk)
                member%wire(:,:size(samples,2))=samples
            end associate
        end do
        call move_alloc(points,edit%mapped)
        edit%samples_current=.true.
    end subroutine

    subroutine apply_deformation_edit(document,edit,changed,error,evaluated,continue_edit)
        type(studio_document_t), intent(inout) :: document
        type(deformation_edit), intent(inout) :: edit
        logical, intent(out) :: changed
        character(:), allocatable, intent(out) :: error
        integer :: i

        logical,optional,intent(in) :: evaluated,continue_edit
        logical :: ready

        changed=.false.
        error='The source geometry changed. Reopen Model → Deform.'
        do i=1,size(edit%ids)
            if(edit%members(i)%revision/=single_patch_revision(edit%kind,edit%ids(i),catalog=document%patches))return
        end do
        ready=.false.
        if(present(evaluated))ready=evaluated.and.allocated(edit%mapped)
        error=''
        if(.not.ready)call preview_deformation_edit(edit,error)
        if(len(error)>0)return
        if(all(edit%mapped==edit%original))return
        if(has_unchanged_handles(edit))return
        call commit_multipatch_patch_edits(document%multipatches,edit%assembly,edit%kind,edit%ids, &
            edit%candidates,'free-form deformation',document%patches,changed,error)
        if(.not.changed.or..not.present(continue_edit))return
        if(.not.continue_edit)return
        call edit%lattice%rebase(edit%mapped,error)
        if(len(error)>0)return
        edit%original=edit%mapped
        edit%unchanged_handles=edit%lattice%volume%get_Xc()
        edit%unchanged_weights=edit%lattice%volume%get_Wc()
        do i=1,size(edit%ids)
            edit%members(i)%revision=single_patch_revision(edit%kind,edit%ids(i),catalog=document%patches)
            call copy_single_patch_geometry(edit%kind,edit%ids(i),edit%candidates(i)%geometry,catalog=document%patches)
        end do
    end subroutine
end module studio_deformation_edit
