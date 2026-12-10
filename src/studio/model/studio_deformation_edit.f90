module studio_deformation_edit
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
    use, intrinsic :: iso_fortran_env, only: int64
    use forcad, only: rk,nurbs_control_lattice,nurbs_volume,nurbs_surface
    use studio_document, only: studio_document_t
    use studio_forcad_evaluation, only: evaluate_patch
    use studio_single_patch, only: single_patch_controls,read_single_patch_controls,copy_single_patch_geometry, &
        single_patch_revision,patch_inspection,read_patch_inspection
    use studio_multipatch_controls, only: multipatch_controls_t,read_document_multipatch_controls
    use studio_forcad, only: studio_native_patch,replace_native_controls,sample_patch_geometry, &
        native_knot_axis,replace_native_knot_values,closest_point_on_patch
    use studio_multipatch_collection, only: commit_multipatch_patch_edits,validate_multipatch_patch_edits
    implicit none(type,external)
    private
    public :: deformation_edit,begin_deformation_edit,preview_deformation_edit,apply_deformation_edit

    public :: edit_lattice_structure,change_lattice_handles,pin_geometry_control,deformation_boundary_mask
    public :: set_deformation_boundary_pin,preview_validated_deformation,prepare_surface_grab,surface_pull_frame

    type :: deformation_member
        integer :: first,last
        integer(int64) :: revision
        real(rk), allocatable :: weights(:),wire(:,:)
    end type
    type :: deformation_edit
        real(rk), allocatable :: unchanged_handles(:,:),unchanged_weights(:)
        type(nurbs_control_lattice) :: lattice
        integer :: kind,assembly,resolution(3)
        integer, allocatable :: ids(:)
        type(deformation_member), allocatable :: members(:)
        type(studio_native_patch), allocatable :: candidates(:)
        real(rk), allocatable :: original(:,:),mapped(:,:)
        logical, allocatable :: movable(:),pinned(:)
        logical, allocatable :: direct_pins(:),boundary_pins(:,:)
        integer, allocatable :: boundary_pin_depth(:)
    end type
contains

    subroutine begin_deformation_edit(document,kind,ids,assembly,edit,error,controls)
        type(studio_document_t), intent(in) :: document
        integer, intent(in) :: kind,ids(:),assembly
        type(deformation_edit), intent(out) :: edit
        character(:), allocatable, intent(out) :: error
        integer, optional, intent(in) :: controls(:,:) ! (patch ID, local control ID)
        type(single_patch_controls), allocatable :: data(:)
        integer :: i,p,total,first,last,k

        error='Select a curve, surface, volume, or multipatch.'
        if(kind<1.or.kind>3.or.size(ids)==0)return
        edit%kind=kind
        edit%assembly=assembly
        edit%ids=ids
        allocate(edit%members(size(ids)),edit%candidates(size(ids)),data(size(ids)))
        total=0
        do i=1,size(ids)
            if(any(ids(:i-1)==ids(i)))return
            call read_single_patch_controls(kind,data(i),ids(i),document%patches)
            if(.not.data(i)%valid)return
            call copy_single_patch_geometry(kind,ids(i),edit%candidates(i)%geometry,catalog=document%patches)
            if(.not.allocated(edit%candidates(i)%geometry))return
            edit%members(i)%revision=single_patch_revision(kind,ids(i),catalog=document%patches)
            edit%members(i)%first=total+1
            if(size(data(i)%weights)>huge(total)-total)return
            total=total+size(data(i)%weights)
            edit%members(i)%last=total
            edit%members(i)%weights=data(i)%weights
        end do
        allocate(edit%original(total,3),edit%movable(total))
        allocate(edit%pinned(total),source=.false.)
        edit%movable=.not.present(controls)
        do i=1,size(ids)
            first=edit%members(i)%first
            last=edit%members(i)%last
            edit%original(first:last,:)=transpose(data(i)%points)
        end do
        if(present(controls))then
            error='Select controls belonging to the active geometry.'
            if(size(controls,1)/=2)return
            do k=1,size(controls,2)
                p=findloc(ids,controls(1,k),dim=1)
                if(p==0)return
                if(controls(2,k)<1.or.controls(2,k)>size(data(p)%weights))return
                edit%movable(edit%members(p)%first+controls(2,k)-1)=.true.
            end do
        end if
        edit%resolution=1
        edit%resolution(:kind)=merge(29,6,kind==1)
        call edit%lattice%fit(edit%original,error,movable=edit%movable)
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

    subroutine change_lattice_handles(edit,handles,weights,id,row,delta,error,weight)
        type(deformation_edit),intent(inout) :: edit
        real(rk),intent(inout) :: handles(:,:)
        real(rk),allocatable,intent(inout) :: weights(:)
        integer,intent(in) :: id,row
        real(rk),intent(in) :: delta(3)
        character(:),allocatable,intent(out) :: error
        real(rk),optional,intent(in) :: weight
        integer :: counts(3),stride,first,last,i

        error='Choose a current handle and a U, V or W row, or a single handle.'
        if(id<1.or.id>size(handles,1).or.row<0.or.row>3)return
        first=id
        last=id
        stride=1
        if(row>0)then
            counts=edit%lattice%volume%get_nc()
            stride=product(counts(:row-1))
            first=id-mod((id-1)/stride,counts(row))*stride
            last=first+(counts(row)-1)*stride
        end if
        error='Use finite handle coordinates and positive finite weights.'
        if(present(weight))then
            if(.not.ieee_is_finite(weight).or.weight<=0.0_rk)return
        end if
        do i=first,last,stride
            if(.not.all(ieee_is_finite(handles(i,:)+delta)))return
        end do
        if(any(delta/=0.0_rk))then
            do i=first,last,stride
                handles(i,:)=handles(i,:)+delta
            end do
            call edit%lattice%volume%modify_Xc(handles)
            if(.not.edit%lattice%volume%err%ok)return
        end if
        if(present(weight))then
            if(size(weights)==0)then
                deallocate(weights)
                allocate(weights(size(handles,1)),source=1.0_rk)
            end if
            weights(first:last:stride)=weight
            call edit%lattice%volume%modify_Wc(weights)
            if(.not.edit%lattice%volume%err%ok)return
        end if
        error=''
    end subroutine

    subroutine pin_geometry_control(edit,control,pinned)
        type(deformation_edit),intent(inout) :: edit
        integer,intent(in) :: control
        logical,intent(in) :: pinned
        integer :: i

        if(.not.allocated(edit%pinned))return
        if(control<1.or.control>size(edit%pinned))return
        if(allocated(edit%direct_pins))then
            do i=1,size(edit%pinned)
                if(all(edit%original(i,:)==edit%original(control,:)))edit%direct_pins(i)=pinned
            end do
            edit%pinned=edit%direct_pins.or.edit%boundary_pin_depth>0
        else
            do i=1,size(edit%pinned)
                if(all(edit%original(i,:)==edit%original(control,:)))edit%pinned(i)=pinned
            end do
        end if
    end subroutine

    subroutine deformation_boundary_mask(document,edit,patch_id,side,mask,error)
        type(studio_document_t),intent(in) :: document
        type(deformation_edit),intent(in) :: edit
        integer,intent(in) :: patch_id,side
        logical,allocatable,intent(out) :: mask(:)
        character(:),allocatable,intent(out) :: error
        type(patch_inspection) :: patch
        type(multipatch_controls_t) :: shared
        logical,allocatable :: global(:)
        integer :: member,rank,axis,offset,degree,count,first,last,stride,edge,i,j,group_member,n

        error='Choose a boundary of a patch in the active deformation.'
        if(.not.allocated(edit%ids).or..not.allocated(edit%members).or..not.allocated(edit%pinned))return
        rank=edit%kind
        if(rank<1.or.rank>3.or.side<1.or.side>2*rank)return
        member=findloc(edit%ids,patch_id,dim=1)
        if(member==0)return
        error='Source geometry changed. Reopen the deformation preview.'
        do i=1,size(edit%ids)
            if(edit%members(i)%revision/=single_patch_revision(rank,edit%ids(i),document%patches))return
        end do

        axis=(side+1)/2
        call read_patch_inspection(rank,patch_id,document%patches,patch,0,0,0,0)
        error='That boundary geometry is unavailable.'
        if(.not.patch%valid)return
        degree=patch%degree(axis)
        count=patch%knot_counts(axis)
        if(degree<0.or.degree>=count)return
        offset=0
        if(mod(side,2)==0)offset=count-degree-1
        call read_patch_inspection(rank,patch_id,document%patches,patch,offset,degree+1,0,0)
        if(.not.patch%valid.or..not.allocated(patch%axes(axis)%knots))return
        if(size(patch%axes(axis)%knots)/=degree+1)return
        edge=merge(1,2,mod(side,2)==1)
        if(any(patch%axes(axis)%knots/=patch%bounds(edge,axis)))then
            error='An unclamped boundary is not a single control row. Pin individual controls instead.'
            return
        end if

        first=edit%members(member)%first
        last=edit%members(member)%last
        n=last-first+1
        if(patch%control_count/=int(n,int64))return
        if(any(patch%control_counts(:rank)<1))return
        stride=product(patch%control_counts(:axis-1))
        edge=merge(0,patch%control_counts(axis)-1,mod(side,2)==1)
        if(edit%assembly>0)then
            call read_document_multipatch_controls(document,edit%assembly,shared)
            error='Validate the assembly joins before pinning this boundary.'
            if(.not.shared%valid)return
            if(any(shared%map<1).or.any(shared%map>size(shared%weights)))return
            allocate(global(size(shared%weights)),source=.false.)
            group_member=findloc(shared%members,patch_id,dim=1)
            if(group_member==0)return
            if(shared%offsets(group_member+1)-shared%offsets(group_member)/=n)return
            do i=0,n-1
                if(mod(i/stride,patch%control_counts(axis))/=edge)cycle
                global(shared%map(shared%offsets(group_member)+i+1))=.true.
            end do
            allocate(mask(size(edit%pinned)),source=.false.)
            do j=1,size(edit%ids)
                group_member=findloc(shared%members,edit%ids(j),dim=1)
                if(group_member==0)return
                first=edit%members(j)%first
                last=edit%members(j)%last
                offset=shared%offsets(group_member)
                if(shared%offsets(group_member+1)-offset/=last-first+1)return
                mask(first:last)=global(shared%map(offset+1:offset+last-first+1))
            end do
        else
            allocate(mask(size(edit%pinned)),source=.false.)
            do i=0,n-1
                mask(first+i)=mod(i/stride,patch%control_counts(axis))==edge
            end do
        end if
        error=''
    end subroutine deformation_boundary_mask

    subroutine set_deformation_boundary_pin(document,edit,patch_id,side,pin,error)
        type(studio_document_t),intent(in) :: document
        type(deformation_edit),intent(inout) :: edit
        integer,intent(in) :: patch_id,side
        logical,intent(in) :: pin
        character(:),allocatable,intent(out) :: error
        logical,allocatable :: mask(:)
        integer :: member,step

        call deformation_boundary_mask(document,edit,patch_id,side,mask,error)
        if(len(error)>0)return
        member=findloc(edit%ids,patch_id,dim=1)
        if(.not.allocated(edit%boundary_pins))then
            if(.not.pin)return
            allocate(edit%boundary_pins(2*edit%kind,size(edit%ids)),source=.false.)
            allocate(edit%boundary_pin_depth(size(edit%pinned)),source=0)
            edit%direct_pins=edit%pinned
        end if
        if(edit%boundary_pins(side,member).eqv.pin)return
        step=merge(1,-1,pin)
        where(mask)edit%boundary_pin_depth=edit%boundary_pin_depth+step
        edit%boundary_pins(side,member)=pin
        edit%pinned=edit%direct_pins.or.edit%boundary_pin_depth>0
    end subroutine set_deformation_boundary_pin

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
        real(rk), allocatable :: points(:,:),unused(:,:)
        integer :: i
        call edit%lattice%evaluate(points,error,edit%pinned)
        if(len(error)>0)return
        do i=1,size(edit%ids)
            associate(member=>edit%members(i),geometry=>edit%candidates(i)%geometry)
                if(.not.replace_native_controls(geometry,points(member%first:member%last,:),member%weights,.true.,.false.))then
                    error='ForCAD could not update the patch control net.'
                    return
                end if
                if(.not.sample_patch_geometry(geometry,edit%resolution,member%wire,unused))then
                    error='ForCAD could not sample the deformed patch.'
                    return
                end if
            end associate
        end do
        call move_alloc(points,edit%mapped)
    end subroutine

    subroutine surface_pull_frame(document,edit,member,side,point,normal,normalized,error,site,site_valid)
        type(studio_document_t),intent(in) :: document
        type(deformation_edit),intent(in) :: edit
        integer,intent(in) :: member,side
        real(rk),intent(out) :: point(3),normal(3),normalized(3)
        character(:),allocatable,intent(out) :: error
        real(rk),optional,intent(in) :: site(3)
        logical,optional,intent(out) :: site_valid
        type(patch_inspection) :: patch
        real(rk),parameter :: probes(2,5)=reshape([0.5_rk,0.5_rk,0.3_rk,0.5_rk,0.7_rk,0.5_rk, &
            0.5_rk,0.3_rk,0.5_rk,0.7_rk],[2,5])
        real(rk) :: parameter(3),tangent(3,3),length,alignment
        real(rk),allocatable :: value(:),mapped(:,:)
        class(*),allocatable :: native
        integer :: axis,u,v,order(3),trial,i,first,last,trials
        logical :: ready

        if(present(site_valid))site_valid=.false.
        point=0.0_rk
        normal=0.0_rk
        normalized=0.5_rk
        error='Choose an available, unpinned surface or volume face.'
        if(.not.allocated(edit%ids).or..not.allocated(edit%members).or..not.allocated(edit%candidates))return
        if(edit%kind<2.or.edit%kind>3.or.member<1.or.member>size(edit%ids))return
        if(side<1.or.side>merge(6,1,edit%kind==3))return
        if(allocated(edit%boundary_pins))then
            if(edit%boundary_pins(side,member))return
        end if
        call read_patch_inspection(edit%kind,edit%ids(member),document%patches,patch,0,0,0,0)

        if(.not.patch%valid.or..not.allocated(edit%candidates(member)%geometry))return
        if(edit%members(member)%revision/=single_patch_revision(edit%kind,edit%ids(member),document%patches))return
        call copy_single_patch_geometry(edit%kind,edit%ids(member),native,catalog=document%patches)
        if(.not.allocated(native))return
        first=edit%members(member)%first
        last=edit%members(member)%last
        call edit%lattice%evaluate(mapped,error,edit%pinned(first:last),first,last)
        if(len(error)>0)return
        error='The edited controls could not be evaluated at this face.'
        if(.not.replace_native_controls(native,mapped,edit%members(member)%weights,.true.,.false.))return
        axis=3
        if(edit%kind==3)axis=(side+1)/2
        u=mod(axis,3)+1
        v=mod(axis+1,3)+1
        normalized(axis)=real(mod(side+1,2),rk)
        error='This face has no stable pull direction. Use Grab surface to reshape it in the view plane.'
        trials=size(probes,2)
        if(present(site))trials=1
        do trial=1,trials
            if(present(site))then
                if(.not.all(ieee_is_finite(site)).or.any(site<0.0_rk).or.any(site>1.0_rk))return
                normalized(u)=site(u)
                normalized(v)=site(v)
            else
                normalized(u)=probes(1,trial)
                normalized(v)=probes(2,trial)
            end if
            parameter=(1.0_rk-normalized)*patch%bounds(1,:)+normalized*patch%bounds(2,:)
            value=evaluate_patch(native,parameter,[0,0,0])
            if(size(value)/=3.or..not.all(ieee_is_finite(value)))cycle
            point=value
            if(present(site_valid))site_valid=.true.
            ready=.true.
            do i=1,edit%kind
                order=0
                order(i)=1
                value=evaluate_patch(native,parameter,order)
                if(size(value)/=3.or..not.all(ieee_is_finite(value)))then
                    ready=.false.
                    exit
                end if
                length=norm2(value)
                if(length<=tiny(1.0_rk).or..not.ieee_is_finite(length))then
                    ready=.false.
                    exit
                end if
                tangent(:,i)=value/length
            end do
            if(.not.ready)cycle
            normal=tangent([2,3,1],u)*tangent([3,1,2],v)-tangent([3,1,2],u)*tangent([2,3,1],v)
            length=norm2(normal)
            if(length<sqrt(epsilon(1.0_rk)))cycle
            normal=normal/length
            if(edit%kind==3)then
                alignment=dot_product(normal,tangent(:,axis))
                if(abs(alignment)<sqrt(epsilon(1.0_rk)))cycle
                if(alignment*(2.0_rk*normalized(axis)-1.0_rk)<0.0_rk)normal=-normal
            end if
            error=''
            return
        end do
        normal=0.0_rk
    end subroutine surface_pull_frame

    subroutine prepare_surface_grab(document,edit,member,side,query,radius,point,influence,error,normalized,native_parameters)
        type(studio_document_t),intent(in) :: document
        type(deformation_edit),intent(in) :: edit
        integer,intent(in) :: member,side
        real(rk),intent(in) :: query(3),radius
        real(rk),intent(out) :: point(3)
        real(rk),allocatable,intent(out) :: influence(:)
        character(:),allocatable,intent(out) :: error
        real(rk),intent(in),optional :: normalized(3)
        real(rk),intent(out),optional :: native_parameters(3)
        real(rk),allocatable :: basis(:),weights(:),response(:),mapped(:,:)
        class(*),allocatable :: native
        type(patch_inspection) :: patch
        real(rk) :: parameter(3),gain
        integer :: first,last

        point=0.0_rk
        if(present(native_parameters))native_parameters=0.0_rk
        error='Choose a current unpinned surface or volume face.'
        if(.not.allocated(edit%ids).or..not.allocated(edit%members).or..not.allocated(edit%candidates))return
        if(edit%kind<2.or.edit%kind>3.or.member<1.or.member>size(edit%ids))return
        if(side<1.or.side>merge(6,1,edit%kind==3))return
        if(.not.all(ieee_is_finite([query,radius])).or.radius<=0.0_rk)return
        if(allocated(edit%boundary_pins))then
            if(edit%boundary_pins(side,member))return
        end if
        if(edit%members(member)%revision/=single_patch_revision(edit%kind,edit%ids(member),document%patches))return
        if(.not.allocated(edit%candidates(member)%geometry))return
        first=edit%members(member)%first
        last=edit%members(member)%last
        if(.not.any(edit%movable(first:last).and..not.edit%pinned(first:last)))return
        call read_patch_inspection(edit%kind,edit%ids(member),document%patches,patch,0,0,0,0)
        if(.not.patch%valid)return
        call copy_single_patch_geometry(edit%kind,edit%ids(member),native,catalog=document%patches)
        if(.not.allocated(native))return
        ! Ordered Assistant edit lists may have changed lattice handles since the last paint.
        ! Bind to their current native controls, without resampling the preview.
        call edit%lattice%evaluate(mapped,error,edit%pinned(first:last),first,last)
        if(len(error)>0)return
        error='ForCAD could not bind the grab to the selected surface.'
        if(.not.replace_native_controls(native,mapped,edit%members(member)%weights,.true.,.false.))return
        if(.not.closest_point_on_patch(native,side,patch%bounds,normalized,query,point,parameter))return
        select type(native)
        type is(nurbs_surface)
            call native%basis(parameter(:2),basis)
        type is(nurbs_volume)
            call native%basis(parameter,basis)
        end select
        if(.not.allocated(basis))return
        if(size(basis)/=last-first+1.or..not.all(ieee_is_finite(basis)))return
        call edit%lattice%grab_influence(point,radius,weights,error)
        if(len(error)>0)return
        allocate(response(size(basis)))
        call edit%lattice%grab_response(weights,first,edit%pinned(first:last),response,error)
        if(len(error)>0)return
        gain=dot_product(basis,response)
        error='That point cannot follow the drag with these pins. Try a wider grab or pick another point.'
        if(.not.ieee_is_finite(gain).or.gain<=0.0_rk)return
        if(gain<maxval(abs(weights))/8.0_rk)return
        influence=weights/gain
        if(present(native_parameters))native_parameters=parameter
        error=''
    end subroutine prepare_surface_grab

    subroutine preview_validated_deformation(document,edit,error)
        type(studio_document_t),intent(in) :: document
        type(deformation_edit),intent(inout) :: edit
        character(:),allocatable,intent(out) :: error

        integer,allocatable :: slots(:)
        type(studio_native_patch),allocatable :: proposals(:)

        call preview_deformation_edit(edit,error)
        if(len(error)>0)return
        call gather_changed_members(edit,slots,proposals)
        if(size(slots)==0)return
        call validate_multipatch_patch_edits(document%multipatches,edit%assembly,edit%kind, &
            edit%ids(slots),proposals,document%patches,error)
        call restore_changed_members(edit,slots,proposals)
    end subroutine preview_validated_deformation

    subroutine apply_deformation_edit(document,edit,changed,error)
        type(studio_document_t), intent(inout) :: document
        type(deformation_edit), intent(inout) :: edit
        logical, intent(out) :: changed
        character(:), allocatable, intent(out) :: error
        integer,allocatable :: slots(:)
        type(studio_native_patch),allocatable :: proposals(:)
        integer :: i

        changed=.false.
        error='The source geometry changed. Reopen Model → Deform.'
        do i=1,size(edit%ids)
            if(edit%members(i)%revision/=single_patch_revision(edit%kind,edit%ids(i),catalog=document%patches))return
        end do
        call preview_deformation_edit(edit,error)
        if(len(error)>0)return
        if(all(edit%mapped==edit%original))return
        if(has_unchanged_handles(edit))return
        call gather_changed_members(edit,slots,proposals)
        if(size(slots)==0)return
        call commit_multipatch_patch_edits(document%multipatches,edit%assembly,edit%kind,edit%ids(slots), &
            proposals,'free-form deformation',document%patches,changed,error)
        if(.not.changed)call restore_changed_members(edit,slots,proposals)
    end subroutine apply_deformation_edit

    subroutine gather_changed_members(edit,slots,proposals)
        type(deformation_edit),intent(inout) :: edit
        integer,allocatable,intent(out) :: slots(:)
        type(studio_native_patch),allocatable,intent(out) :: proposals(:)
        logical :: altered(size(edit%ids))
        integer :: i,first,last

        do i=1,size(edit%ids)
            first=edit%members(i)%first
            last=edit%members(i)%last
            altered(i)=any(edit%mapped(first:last,:)/=edit%original(first:last,:))
        end do
        slots=pack([(i,i=1,size(altered))],altered)
        allocate(proposals(size(slots)))
        do i=1,size(slots)
            call move_alloc(edit%candidates(slots(i))%geometry,proposals(i)%geometry)
        end do
    end subroutine gather_changed_members

    subroutine restore_changed_members(edit,slots,proposals)
        type(deformation_edit),intent(inout) :: edit
        integer,intent(in) :: slots(:)
        type(studio_native_patch),intent(inout) :: proposals(:)
        integer :: i

        do i=1,size(slots)
            call move_alloc(proposals(i)%geometry,edit%candidates(slots(i))%geometry)
        end do
    end subroutine restore_changed_members
end module studio_deformation_edit
