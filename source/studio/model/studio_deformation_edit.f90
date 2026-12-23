module studio_deformation_edit
    use fordebug, only: debug,debug_error
    use, intrinsic :: iso_fortran_env, only: int64
    use forcad, only: rk,nurbs_control_lattice,nurbs_volume
    use studio_document, only: studio_document_t
    use studio_single_patch, only: copy_single_patch_geometry,single_patch_revision
    use studio_forcad, only: studio_native_patch,get_native_controls,replace_native_controls,sample_patch_geometry
    use studio_multipatch_collection, only: commit_multipatch_patch_edits
    implicit none(type,external)
    private
    public :: deformation_edit,begin_deformation_edit,preview_deformation_edit,apply_deformation_edit

    public :: edit_lattice_structure,pin_geometry_control,deformation_error
    public :: can_link_lattice,create_deformed_copy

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
        logical :: samples_current=.false.,fresh_fit=.false.
        integer(int64) :: document_revision=0
        real(rk), allocatable :: original(:,:),mapped(:,:)
        logical, allocatable :: movable(:),pinned(:)
    end type
contains

    subroutine deformation_error(code,message,suggestion,error,diagnostic)
        integer,intent(in) :: code
        character(*),intent(in) :: message,suggestion
        character(:),allocatable,intent(out) :: error
        type(debug),optional,intent(out) :: diagnostic

        error=message
        if(present(diagnostic))call diagnostic%set(code=code,category='workspace',location='deform_selection', &
            message=message,suggestion=suggestion,severity=debug_error)
    end subroutine

    subroutine begin_deformation_edit(document,kind,ids,assembly,edit,error,controls,diagnostic)
        type(debug),optional,intent(out) :: diagnostic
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

        logical,allocatable :: selected(:)

        if(kind<1.or.kind>3.or.size(ids)==0)then
            call deformation_error(2022,'No geometry is selected for deformation.', &
                'Select a curve, surface, volume or multipatch.',error,diagnostic)
            return
        end if
        edit%document_revision=document%document_revision
        allocate(selected(document%patches%patch_count(kind)),source=.false.)
        edit%frame_name=document%frames%name_at(document%frames%active)
        edit%kind=kind
        edit%assembly=assembly
        edit%ids=ids
        allocate(edit%members(size(ids)),edit%candidates(size(ids)),data(size(ids)))
        total=0
        do i=1,size(ids)
            if(ids(i)>=1.and.ids(i)<=size(selected))then
                if(.not.selected(ids(i)))call copy_single_patch_geometry(kind,ids(i),edit%candidates(i)%geometry,catalog=document%patches)
                selected(ids(i))=.true.
            end if
            if(.not.allocated(edit%candidates(i)%geometry))then
                call deformation_error(2023,'A source patch is missing or repeated.', &
                    'Select each existing source patch once.',error,diagnostic)
                return
            end if
            if(.not.get_native_controls(edit%candidates(i)%geometry,points=data(i)%points,weights=edit%members(i)%weights))then
                call deformation_error(2024,'The selected control net is unavailable.', &
                    'Select a patch with an editable control net.',error,diagnostic)
                return
            end if
            edit%members(i)%revision=single_patch_revision(kind,ids(i),catalog=document%patches)
            if(size(edit%members(i)%weights)>huge(total)-total)then
                call deformation_error(2025,'The combined control count exceeds the supported index range.', &
                    'Select fewer source patches.',error,diagnostic)
                return
            end if
            edit%members(i)%first=total+1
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
            if(size(controls,1)/=2)then
                call deformation_error(2026,'The control selection needs patch and control IDs.', &
                    'Supply one patch and control pair per selected control.',error,diagnostic)
                return
            end if
            do k=1,size(controls,2)
                p=findloc(ids,controls(1,k),dim=1)
                if(p==0)exit
                if(controls(2,k)<1.or.controls(2,k)>size(edit%members(p)%weights))exit
                edit%movable(edit%members(p)%first+controls(2,k)-1)=.true.
            end do
            if(k<=size(controls,2))then
                call deformation_error(2027,'A selected control does not belong to the active geometry.', &
                    'Select the controls again on the current patches.',error,diagnostic)
                return
            end if
        end if
        edit%resolution=1
        edit%resolution(:kind)=merge(29,6,kind==1)
        call edit%lattice%fit(edit%original,error,movable=edit%movable,frame=document%frames%current(),diagnostic=diagnostic)
        if(len(error)>0)return
        edit%unchanged_handles=edit%lattice%volume%get_Xc()
        edit%unchanged_weights=edit%lattice%volume%get_Wc()
        ! A fresh fit binds the undeformed coordinates exactly. Only the wire needs sampling.
        edit%fresh_fit=size(ids)==1.and.assembly==0.and..not.present(controls)
        edit%mapped=edit%original
        call sample_deformation_members(edit%members,edit%candidates,edit%resolution,edit%original,edit%samples_current,error,diagnostic)
    end subroutine

    subroutine edit_lattice_structure(edit,operation,axis,error,value,tolerance,upper,diagnostic)
        type(debug), optional, intent(out) :: diagnostic
        type(deformation_edit), intent(inout) :: edit
        character(*), intent(in) :: operation
        integer, intent(in) :: axis
        character(:), allocatable, intent(out) :: error
        real(rk), optional, intent(in) :: value,tolerance,upper
        type(nurbs_volume) :: candidate,previous
        type(debug) :: issue
        real(rk), allocatable :: knots(:)
        real(rk) :: tol
        integer :: accepted,d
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
            if(operation=='insert')then
                call candidate%insert_knots(axis,[value],[1])
            else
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
            if(.not.any(knots==value))return
            where(knots==value)knots=upper
            call candidate%modify_knots(axis,knots)
        case('elevate')
            call candidate%elevate_degree(axis,1)
        case('reduce')
            call candidate%reduce_degree(axis,1,tol,accepted,diagnostic=issue)
            if(accepted==0)then
                if(present(diagnostic))diagnostic=issue
                error=trim(issue%get_message())
                return
            end if
        case('domain')
            error='Enter increasing bounds for the lattice domain.'
            if(.not.present(value).or..not.present(upper))return
            candidate=edit%lattice%volume%reparameterize(axis,value,upper)
        case default
            error='Unknown lattice operation.'
            return
        end select
        if(.not.candidate%err%ok)then
            if(present(diagnostic))diagnostic=candidate%err
            error=trim(candidate%err%get_message())
            return
        end if
        previous=edit%lattice%volume
        edit%lattice%volume=candidate
        call preview_deformation_edit(edit,error,diagnostic)
        if(len(error)>0)then
            edit%lattice%volume=previous
            return
        end if
        edit%fresh_fit=.false.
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
        if(.not.allocated(edit%pinned))return
        if(control<1.or.control>size(edit%pinned))return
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

    subroutine preview_deformation_edit(edit,error,diagnostic)
        type(deformation_edit),intent(inout) :: edit
        character(:),allocatable,intent(out) :: error
        type(debug),optional,intent(out) :: diagnostic
        real(rk),allocatable :: points(:,:)

        call edit%lattice%evaluate(points,error,edit%pinned,diagnostic)
        if(len(error)>0)then
            edit%samples_current=.false.
            return
        end if
        call sample_deformation_members(edit%members,edit%candidates,edit%resolution,points,edit%samples_current, &
            error,diagnostic,edit%mapped)
        if(len(error)==0)call move_alloc(points,edit%mapped)
    end subroutine

    subroutine sample_deformation_members(members,candidates,resolution,points,current,error,diagnostic,previous)
        type(deformation_member),intent(inout) :: members(:)
        type(studio_native_patch),intent(inout) :: candidates(:)
        integer,intent(in) :: resolution(3)
        real(rk),intent(in) :: points(:,:)
        logical,intent(inout) :: current
        character(:),allocatable,intent(out) :: error
        type(debug),optional,intent(out) :: diagnostic
        real(rk),optional,intent(in) :: previous(:,:)
        type(debug) :: issue
        real(rk),allocatable :: samples(:,:)
        integer :: i
        logical :: reuse

        reuse=current.and.present(previous)
        current=.false.
        do i=1,size(members)
            associate(member=>members(i),geometry=>candidates(i)%geometry)
                if(reuse.and.allocated(member%wire))then
                    if(all(points(member%first:member%last,:)==previous(member%first:member%last,:)))cycle
                end if
                if(present(previous))then
                    if(.not.replace_native_controls(geometry,points(member%first:member%last,:),member%weights,.true.,.false.,issue))then
                        if(present(diagnostic))diagnostic=issue
                        error=trim(issue%get_message())
                        return
                    end if
                end if
                if(.not.sample_patch_geometry(geometry,resolution,samples,diagnostic=issue))then
                    if(present(diagnostic))diagnostic=issue
                    error=trim(issue%get_message())
                    return
                end if
                call move_alloc(samples,member%wire)
            end associate
        end do
        current=.true.
        error=''
    end subroutine

    logical function current_deformation(document,edit) result(ready)
        type(studio_document_t),intent(in) :: document
        type(deformation_edit),intent(in) :: edit
        integer :: i

        ready=edit%document_revision==document%document_revision.and.allocated(edit%ids)
        if(ready)then
            do i=1,size(edit%ids)
                ready=edit%members(i)%revision==single_patch_revision(edit%kind,edit%ids(i),catalog=document%patches)
                if(.not.ready)exit
            end do
        end if
    end function

    ! Core re-fits the lattice on regeneration. Only a fresh, complete source
    ! matches that operation. Pins and structural edits remain direct edits.
    logical function can_link_lattice(document,edit) result(available)
        use forcad, only: coordinate_frame
        type(studio_document_t),intent(in) :: document
        type(deformation_edit),intent(in) :: edit
        type(coordinate_frame) :: fitted,current

        available=.false.
        if(.not.edit%fresh_fit)return
        if(.not.current_deformation(document,edit))return
        if(any(edit%pinned))return
        if(document%patches%linked_feature(edit%kind,edit%ids(1))==0)return
        if(edit%frame_name/=document%frames%name_at(document%frames%active))return
        fitted=edit%lattice%get_frame()
        current=document%frames%current()
        if(any(fitted%axes/=current%axes))return
        available=has_unchanged_handles(edit)
    end function

    subroutine create_deformed_copy(document,edit,handle,row,inputs,unit,id,error,diagnostic)
        use forcad_model_operations, only: deformation
        use studio_dimensions, only: dimension_edit,resolve_fields
        use studio_parametric, only: create_design_patch
        type(studio_document_t),intent(inout) :: document
        type(deformation_edit),intent(in) :: edit
        integer,intent(in) :: handle,row,unit
        character(*),intent(in) :: inputs(4)
        integer,intent(out) :: id
        character(:),allocatable,intent(out) :: error
        type(debug),optional,intent(out) :: diagnostic
        type(dimension_edit) :: feature
        real(rk) :: values(4)
        character(*),parameter :: names(*)=[character(8)::'Offset X','Offset Y','Offset Z','Weight']

        id=0
        error='Open a fresh lattice on one linked patch, without pins or selected controls.'
        if(.not.can_link_lattice(document,edit))return
        feature%kind=edit%kind
        feature%variant=document%patches%patch_count(edit%kind)+1
        feature%source=document%patches%linked_feature(edit%kind,edit%ids(1))
        feature%shape=-deformation
        feature%handle=handle
        feature%row=row
        feature%nc=edit%lattice%volume%get_nc()
        feature%frame_index=document%frames%active
        feature%base=document%frames%current()
        call resolve_fields(document%patches%design,document%model_unit,edit%kind,feature%variant,names,inputs, &
            unit,feature%fields,values,error,number_field=4)
        if(len(error)>0)return
        call create_design_patch(document%patches,feature,'Deformed copy',error,diagnostic)
        if(len(error)==0)id=feature%variant
    end subroutine

    subroutine apply_deformation_edit(document,edit,changed,error,evaluated,continue_edit,diagnostic)
        type(debug),optional,intent(out) :: diagnostic
        type(studio_document_t), intent(inout) :: document
        type(deformation_edit), intent(inout) :: edit
        logical, intent(out) :: changed
        character(:), allocatable, intent(out) :: error
        integer :: i

        logical,optional,intent(in) :: evaluated,continue_edit
        logical :: ready

        changed=.false.
        ready=current_deformation(document,edit)
        if(.not.ready)then
            call deformation_error(2028,'The source geometry changed.', &
                'Select the current geometry and reopen Model → Deform.',error,diagnostic)
            return
        end if
        ready=.false.
        if(present(evaluated))ready=evaluated.and.edit%samples_current.and.allocated(edit%mapped)
        error=''
        if(.not.ready)call preview_deformation_edit(edit,error,diagnostic)
        if(len(error)>0)return
        if(all(edit%mapped==edit%original))return
        if(has_unchanged_handles(edit))return
        call commit_multipatch_patch_edits(document%multipatches,edit%assembly,edit%kind,edit%ids, &
            edit%candidates,'free-form deformation',document%patches,changed,error,diagnostic=diagnostic)
        if(.not.changed.or..not.present(continue_edit))return
        if(.not.continue_edit)return
        edit%fresh_fit=.false.
        call edit%lattice%rebase(edit%mapped,error,diagnostic)
        if(len(error)>0)return
        edit%document_revision=document%document_revision
        edit%original=edit%mapped
        edit%unchanged_handles=edit%lattice%volume%get_Xc()
        edit%unchanged_weights=edit%lattice%volume%get_Wc()
        do i=1,size(edit%ids)
            edit%members(i)%revision=single_patch_revision(edit%kind,edit%ids(i),catalog=document%patches)
            call copy_single_patch_geometry(edit%kind,edit%ids(i),edit%candidates(i)%geometry,catalog=document%patches)
        end do
    end subroutine
end module studio_deformation_edit
