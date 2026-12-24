module studio_boundary_operations
    use forcad, only: rk,nurbs_curve,nurbs_surface,nurbs_volume,fillet_corners_checked,chamfer_corners_checked,fill_matched_checked,corner_candidates
    use fordebug, only: debug
    use studio_forcad_transforms, only: studio_native_patch
    use studio_single_patch, only: studio_patch_catalog,publish_native_patches
    use studio_selection, only: selection_target_t
    use studio_construction, only: resolve_construction_profile,profile_dimension
    use studio_construction_draft, only: construction_draft
    implicit none(type,external)
    private
    public :: boundary_action,boundary_label,boundary_input_count,boundary_input_rank,stage_boundary_feature,publish_boundary_feature
    public :: boundary_corners,annotate_boundary_draft,boundary_side_label
    character(5),parameter :: boundary_side_label(6)=[character(5)::'U min','U max','V min','V max','W min','W max']
    character(12),parameter :: boundary_action(4)=[character(12)::'fill_surface','fill_volume','fillet','chamfer']
    character(16),parameter :: boundary_label(4)=[character(16)::'Fill surface','Fill volume','Fillet corner','Chamfer corner']
    integer,parameter :: boundary_input_count(4)=[4,6,1,1],boundary_input_rank(4)=[1,2,1,1]
contains
    subroutine stage_boundary_feature(mode,objects,refs,corner,length,output,error,corners,second_distance,auto_arrange,anchor,side_sources,side_axes,trim_points,diagnostic)
        integer,intent(in) :: mode,refs(:),corner
        real(rk),intent(in) :: length
        type(studio_native_patch),intent(in) :: objects(:)
        type(studio_native_patch),intent(out) :: output
        character(:),allocatable,intent(out) :: error
        integer,optional,intent(in) :: corners(:),anchor
        real(rk),optional,intent(in) :: second_distance
        logical,optional,intent(in) :: auto_arrange
        integer,optional,intent(out) :: side_sources(:),side_axes(:,:)
        real(rk),allocatable,optional,intent(out) :: trim_points(:,:,:)
        type(debug),optional,intent(out) :: diagnostic
        integer,allocatable :: vertices(:)
        type(nurbs_curve) :: edges(4)
        type(nurbs_surface) :: faces(6)
        class(*),allocatable :: geometry
        type(debug) :: issue
        integer :: i
        if(present(side_sources))side_sources=0
        if(present(side_axes))side_axes=0
        error='Choose a boundary construction.'
        if(mode<1.or.mode>4)return
        error='Choose the required number of source patches.'
        if(size(refs)/=boundary_input_count(mode).or.any(refs<1).or.any(refs>size(objects)))return
        error='Choose a curve or edge for this construction.'
        if(mode==2)error='Choose six surfaces or faces for the volume.'
        do i=1,size(refs)
            if(.not.allocated(objects(refs(i))%geometry))return
            select type(g=>objects(refs(i))%geometry)
            type is(nurbs_curve)
                if(mode==2)return
                if(mode==1)edges(i)=g
            type is(nurbs_surface)
                if(mode/=2)return
                faces(i)=g
            class default
                return
            end select
        end do
        select case(mode)
        case(1)
            allocate(nurbs_surface::geometry)
            select type(geometry)
            type is(nurbs_surface)
                call fill_matched_checked(edges,geometry,error,auto_arrange,anchor,side_sources,side_axes)
                issue=geometry%err
            end select
        case(2)
            allocate(nurbs_volume::geometry)
            select type(geometry)
            type is(nurbs_volume)
                call fill_matched_checked(faces,geometry,error,auto_arrange,anchor,side_sources,side_axes)
                issue=geometry%err
            end select
        case default  ! Fillet or chamfer
            if(present(corners))then
                vertices=corners
            else
                vertices=[corner]
            end if
            allocate(nurbs_curve::geometry)
            select type(geometry)
            type is(nurbs_curve)
                select type(profile=>objects(refs(1))%geometry)
                type is(nurbs_curve)
                    if(mode==3)then
                        call fillet_corners_checked(profile,vertices,length,geometry,error,trim_points)
                    else
                        call chamfer_corners_checked(profile,vertices,length,geometry,error,second_distance,trim_points)
                    end if
                    issue=geometry%err
                end select
            end select
        end select
        if(present(diagnostic))diagnostic=issue
        if(.not.issue%ok)return
        call move_alloc(geometry,output%geometry)
        error=''
    end subroutine

    subroutine publish_boundary_feature(catalog,mode,targets,corner,length,name,kind,created,error, &
        corners,second_distance,auto_arrange,anchor,side_sources,side_axes,trim_points,candidate,diagnostic)
        type(studio_patch_catalog),intent(inout) :: catalog
        integer,intent(in) :: mode,corner
        type(selection_target_t),intent(in) :: targets(:)
        real(rk),intent(in) :: length
        character(*),intent(in) :: name
        integer,intent(out) :: kind,created
        character(:),allocatable,intent(out) :: error
        integer,optional,intent(in) :: corners(:),anchor
        real(rk),optional,intent(in) :: second_distance
        logical,optional,intent(in) :: auto_arrange
        integer,optional,intent(out) :: side_sources(:),side_axes(:,:)
        real(rk),allocatable,optional,intent(out) :: trim_points(:,:,:)
        type(debug),optional,intent(out) :: diagnostic
        type(studio_native_patch),optional,intent(out) :: candidate
        type(studio_native_patch) :: sources(size(targets)),output(1)
        integer :: i
        if(present(side_sources))side_sources=0
        if(present(side_axes))side_axes=0
        kind=0
        created=0
        error='Choose a construction and give the result a name.'
        if(mode<1.or.mode>4.or.len_trim(name)==0)return
        error='One of the selected source patches is unavailable.'
        if(size(targets)/=boundary_input_count(mode))return
        if(any([(profile_dimension(targets(i))/=boundary_input_rank(mode),i=1,size(targets))]))return
        do i=1,size(targets)
            call resolve_construction_profile(targets(i),sources(i),error,catalog)
            if(len(error)>0)return
        end do
        call stage_boundary_feature(mode,sources,[(i,i=1,size(targets))],corner,length,output(1),error, &
            corners,second_distance,auto_arrange,anchor,side_sources,side_axes,trim_points,diagnostic)
        if(len(error)>0)return
        if(present(candidate))then
            call move_alloc(output(1)%geometry,candidate%geometry)
            return
        end if
        call publish_native_patches(output,[trim(name)],kind,created,error,operation=trim(boundary_label(mode)),catalog=catalog)
    end subroutine
    function boundary_corners(catalog,target) result(vertices)
        type(studio_patch_catalog),intent(in) :: catalog
        type(selection_target_t),intent(in) :: target
        integer,allocatable :: vertices(:)
        type(studio_native_patch) :: patch
        character(:),allocatable :: error
        allocate(vertices(0))
        call resolve_construction_profile(target,patch,error,catalog)
        if(len(error)>0)return
        select type(g=>patch%geometry)
        type is(nurbs_curve)
            vertices=corner_candidates(g)
        end select
    end function

    subroutine annotate_boundary_draft(draft,mode,side_sources,side_axes,trim_points,output_index,corner_ids)
        type(construction_draft),intent(inout) :: draft
        integer,intent(in) :: mode,side_sources(:),side_axes(:,:)
        real(rk),optional,intent(in) :: trim_points(:,:,:)
        integer,optional,intent(in) :: output_index,corner_ids(:)
        integer :: i,n,rank
        i=1
        if(present(output_index))i=output_index
        associate(o=>draft%outlines(i))
            o%mode=mode
            if(mode<=2)then
                n=boundary_input_count(mode)
                rank=boundary_input_rank(mode)
                o%side_sources(:n)=side_sources(:n)
                o%side_axes(:rank,:n)=side_axes(:rank,:n)
            else if(present(trim_points))then
                if(present(corner_ids))o%corner_ids=corner_ids
                allocate(o%trim_points(3,2,size(trim_points,3)),source=0.0_rk)
                o%trim_points(:size(trim_points,1),:,:)=trim_points
                select type(g=>draft%patches(i)%geometry)
                type is(nurbs_curve)
                    call sample_corner_outline(g,o%points,o%counts(1))
                end select
            end if
        end associate
    end subroutine
    subroutine sample_corner_outline(curve,points,count)
        type(nurbs_curve),intent(in) :: curve
        real(rk),allocatable,intent(out) :: points(:,:)
        integer,intent(out) :: count
        integer :: i,j,k,degree,n,m,samples_per_span
        real(rk),allocatable :: knots(:),parameters(:),xyz(:,:)
        degree=curve%get_degree()
        samples_per_span=merge(1,12,degree==1)
        n=curve%get_nc()
        knots=curve%get_knot()
        m=0
        do i=degree+1,n
            if(knots(i+1)>knots(i))m=m+1
        end do
        count=1+m*samples_per_span
        allocate(parameters(count))
        k=0
        do i=degree+1,n
            if(knots(i+1)<=knots(i))cycle
            do j=0,samples_per_span-1
                k=k+1
                parameters(k)=knots(i)+(knots(i+1)-knots(i))*real(j,rk)/samples_per_span
            end do
        end do
        parameters(count)=knots(n+1)
        xyz=curve%cmp_Xg(parameters)
        allocate(points(3,count),source=0.0_rk)
        points(:size(xyz,2),:)=transpose(xyz)
    end subroutine
end module
