! A small writable example for learning how joined NURBS volumes share their wall.
module studio_bow_partition
    use forcad, only: nurbs_volume
    use studio_forcad, only: rk,multipatch_join
    use studio_construction_draft, only: construction_draft,prepare_draft
    implicit none(type,external)
    private
    public :: prepare_bow_partition
contains

    subroutine prepare_bow_partition(draft,error)
        type(construction_draft),allocatable,intent(out) :: draft
        character(:),allocatable,intent(out) :: error
        type(nurbs_volume) :: left,right
        type(multipatch_join) :: seam
        call left%set_hexahedron([1.0_rk,1.0_rk,1.0_rk],[3,3,3])
        call right%set_hexahedron([2.0_rk,1.0_rk,1.0_rk],[3,3,3])
        call right%translate_Xc([1.0_rk,0.0_rk,0.0_rk])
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
end module studio_bow_partition
