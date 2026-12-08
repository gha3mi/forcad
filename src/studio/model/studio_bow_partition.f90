! A small writable example for learning how joined NURBS volumes share their wall.
module studio_bow_partition
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
    use forcad, only: nurbs_volume
    use studio_forcad, only: rk,multipatch_join
    use studio_construction_draft, only: construction_draft,prepare_draft
    use studio_document, only: studio_document_t
    use studio_multipatch_collection, only: count_multipatches
    use studio_single_patch, only: copy_single_patch_geometry
    use studio_multipatch_controls, only: multipatch_controls_t, multipatch_control_preview_t, read_document_multipatch_controls, &
        assembly_control_id, preview_document_multipatch_controls, commit_document_multipatch_controls
    implicit none(type,external)
    private
    public :: prepare_bow_partition, bow_edit_t, begin_bow_edit, bow_wall_limit, bow_volumes, validate_bow_edit, apply_bow_edit
    real(rk),parameter :: bow_wall_limit=0.2_rk, tolerance=1.0e-10_rk
    integer,parameter :: wall_control(2)=[15,13]
    type :: bow_edit_t
        type(multipatch_controls_t) :: baseline
        integer :: group=0,center=0
        real(rk) :: initial=0.0_rk
    end type bow_edit_t
contains

    subroutine make_starter_volumes(left,right)
        type(nurbs_volume),intent(out) :: left,right
        call left%set_hexahedron([1.0_rk,1.0_rk,1.0_rk],[3,3,3])
        call right%set_hexahedron([2.0_rk,1.0_rk,1.0_rk],[3,3,3])
        call right%translate_Xc([1.0_rk,0.0_rk,0.0_rk])
    end subroutine make_starter_volumes

    subroutine prepare_bow_partition(draft,error)
        type(construction_draft),allocatable,intent(out) :: draft
        character(:),allocatable,intent(out) :: error
        type(nurbs_volume) :: left,right
        type(multipatch_join) :: seam
        call make_starter_volumes(left,right)
        error='ForCAD could not create the shared-wall starter.'
        if(.not.left%err%ok.or..not.right%err%ok)return

        allocate(draft)
        allocate(draft%patches(2))
        allocate(draft%patches(1)%geometry,source=left)
        allocate(draft%patches(2)%geometry,source=right)
        draft%names=[character(96)::'Left volume','Right volume']
        draft%assembly='Bow partition'
        seam=multipatch_join(patch_a=1,side_a=2,patch_b=2,side_b=1,continuity=0)
        call prepare_draft(draft,[seam],[.false.],error)
        if(len(error)>0)deallocate(draft)
    end subroutine prepare_bow_partition
    subroutine begin_bow_edit(document,group,edit,error)
        type(studio_document_t),intent(in) :: document
        integer,intent(in) :: group
        type(bow_edit_t),intent(out) :: edit
        character(:),allocatable,intent(out) :: error
        type(nurbs_volume) :: left,right
        class(*),allocatable :: native
        real(rk),allocatable :: expected(:,:),actual(:,:)
        integer :: side,id,k,d
        real(rk) :: control_x

        error='Bow is available for the unmodified Bow partition example.'
        if(group<1.or.group>count_multipatches(document%multipatches))return
        if(document%multipatches%groups(group)%definition%name/='Bow partition')return
        call read_document_multipatch_controls(document,group,edit%baseline)
        if(.not.edit%baseline%valid.or.edit%baseline%kind/=3.or.edit%baseline%smooth_joins)return
        if(size(edit%baseline%members)/=2)return
        if(any(abs(edit%baseline%weights-1.0_rk)>tolerance))return
        id=assembly_control_id(edit%baseline,edit%baseline%members(1),wall_control(1))
        if(id<=0.or.id/=assembly_control_id(edit%baseline,edit%baseline%members(2),wall_control(2)))return
        if(edit%baseline%copies(id)/=2)return
        control_x=edit%baseline%points(1,id)
        if(abs(control_x-1.0_rk)>4.0_rk*bow_wall_limit+tolerance)return
        call make_starter_volumes(left,right)
        do side=1,2
            call copy_single_patch_geometry(3,edit%baseline%members(side),native,catalog=document%patches)
            if(.not.allocated(native))return
            select type(volume=>native)
            type is(nurbs_volume)
                actual=volume%get_Xc()
                if(any(shape(actual)/=[27,3]))return
                do d=1,3
                    if(volume%get_degree(d)/=2)return
                    do k=1,6
                        if(abs(volume%get_knot(d,k)-real((k-1)/3,rk))>tolerance)return
                    end do
                end do
            class default
                return
            end select
            if(side==1)then
                expected=left%get_Xc()
            else
                expected=right%get_Xc()
            end if
            expected(wall_control(side),1)=control_x
            if(any(abs(actual-expected)>tolerance))return
        end do
        edit%group=group
        edit%center=id
        edit%initial=(control_x-1.0_rk)/4.0_rk
        error=''
    end subroutine begin_bow_edit

    pure function bow_volumes(distance) result(volume)
        real(rk),intent(in) :: distance
        real(rk) :: volume(3)
        ! Only for the verified unit-weight quadratic starter: center travel is one quarter
        ! of control travel, and the two tangential basis functions each integrate to 1/3.
        volume=[1.0_rk+4.0_rk*distance/9.0_rk,2.0_rk-4.0_rk*distance/9.0_rk,3.0_rk]
    end function bow_volumes

    subroutine bow_controls(edit,distance,controls,error)
        type(bow_edit_t),intent(in) :: edit
        real(rk),intent(in) :: distance
        type(multipatch_controls_t),intent(out) :: controls
        character(:),allocatable,intent(out) :: error
        error='Choose a wall position within the supported Bow range.'
        if(edit%group<1.or.edit%center<1.or..not.ieee_is_finite(distance))return
        if(abs(distance)>bow_wall_limit)return
        controls=edit%baseline
        controls%points(1,edit%center)=1.0_rk+4.0_rk*distance
        error=''
    end subroutine bow_controls

    subroutine validate_bow_edit(document,edit,distance,error)
        type(studio_document_t),intent(in) :: document
        type(bow_edit_t),intent(in) :: edit
        real(rk),intent(in) :: distance
        character(:),allocatable,intent(out) :: error
        type(multipatch_controls_t) :: controls
        type(multipatch_control_preview_t) :: preview
        call bow_controls(edit,distance,controls,error)
        if(len(error)>0)return
        call preview_document_multipatch_controls(document,edit%group,controls,preview,error)
    end subroutine validate_bow_edit

    subroutine apply_bow_edit(document,edit,distance,changed,error)
        type(studio_document_t),intent(inout) :: document
        type(bow_edit_t),intent(in) :: edit
        real(rk),intent(in) :: distance
        logical,intent(out) :: changed
        character(:),allocatable,intent(out) :: error
        type(multipatch_controls_t) :: controls
        changed=.false.
        call bow_controls(edit,distance,controls,error)
        if(len(error)>0)return
        call commit_document_multipatch_controls(document,edit%group,controls,changed,error)
    end subroutine apply_bow_edit
end module studio_bow_partition
