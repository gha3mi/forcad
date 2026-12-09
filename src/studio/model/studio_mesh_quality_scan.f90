! Bounded mesh quality pages for Studio and its Assistant. No viewport calls.
module studio_mesh_quality_scan
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
    use forcad, only: rk
    use forcad_utils, only: mesh_cell_quality
    use studio_document, only: studio_document_t,document_mesh_valid
    implicit none(type,external)
    private
    public :: mesh_quality_page,scan_mesh_quality

    integer,parameter :: finding_limit=16
    type :: mesh_quality_finding
        integer :: number=0,patch=0,part_cell=0
        real(rk) :: jacobian=0.0_rk,edge_ratio=0.0_rk
        logical :: inverted=.false.
    end type mesh_quality_finding

    type :: mesh_quality_page
        integer :: total=0,last=0,used=0,inverted=0,near=0,next_finding_offset=-1
        type(mesh_quality_finding) :: findings(finding_limit)
    end type mesh_quality_page

contains

    subroutine scan_mesh_quality(document,id,offset,limit,threshold,page,error)
        type(studio_document_t),intent(in) :: document
        integer,intent(in) :: id,offset,limit
        real(rk),intent(in) :: threshold
        type(mesh_quality_page),intent(out) :: page
        character(:),allocatable,intent(out) :: error
        integer :: base,part,cell,node,ndim,n,rank,number
        real(rk) :: points(3,8),jacobian,ratio
        logical :: inverted

        error='The mesh is missing or out of date. Regenerate it before checking cell quality.'
        if(.not.document_mesh_valid(document,id))return
        error='Use a nonnegative offset, a positive limit and a threshold from zero to one.'
        if(offset<0.or.limit<1.or..not.ieee_is_finite(threshold).or.threshold<0.0_rk.or.threshold>1.0_rk)return
        associate(mesh=>document%meshes(id))
            page%total=mesh%elements
            error='The offset exceeds the mesh cell count.'
            if(offset>page%total)return
            page%last=offset+min(page%total-offset,limit)
            rank=mesh%kind
            error='The mesh has unsupported or invalid cell geometry.'
            if(rank<1.or.rank>3.or..not.allocated(mesh%parts))return
            n=2**rank
            base=0
            points=0.0_rk
            do part=1,size(mesh%parts)
                if(base>=page%last)exit
                associate(data=>mesh%parts(part))
                    if(.not.allocated(data%points).or..not.allocated(data%cells))return
                    ndim=size(data%points,2)
                    if(ndim<1.or.ndim>3.or.size(data%cells,2)/=n)return
                    do cell=max(1,offset-base+1),min(size(data%cells,1),page%last-base)
                        points=0.0_rk
                        do node=1,n
                            if(data%cells(cell,node)<1.or.data%cells(cell,node)>size(data%points,1))return
                            points(:ndim,node)=data%points(data%cells(cell,node),:)
                        end do
                        call mesh_cell_quality(points(:,:n),rank,jacobian,ratio)
                        inverted=jacobian<0.0_rk
                        if(inverted)then
                            page%inverted=page%inverted+1
                        else if(min(jacobian,ratio)<=threshold)then
                            page%near=page%near+1
                        else
                            cycle
                        end if
                        number=base+cell
                        if(page%used>=finding_limit)then
                            if(page%next_finding_offset<0)page%next_finding_offset=number-1
                            cycle
                        end if
                        page%used=page%used+1
                        page%findings(page%used)=mesh_quality_finding(number,data%variant,cell,jacobian,ratio,inverted)
                    end do
                    base=base+size(data%cells,1)
                end associate
            end do
            if(base<page%last)return
        end associate
        error=''
    end subroutine scan_mesh_quality
end module studio_mesh_quality_scan
