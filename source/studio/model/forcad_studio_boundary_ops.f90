module forcad_studio_boundary_ops
    use forcad_core, only: rk, curve_t => curve, surface_t => surface, volume_t => volume
    use fordebug, only: debug
    use forcad_studio_core_transforms, only: studio_native_patch
    use forcad_studio_patch, only: studio_patch_catalog
    use forcad_studio_selection, only: selection_target_t
    use forcad_studio_construction, only: resolve_construction_profile,profile_dimension
    use forcad_studio_create_draft, only: construction_draft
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
        type(curve_t) :: edges(4)
        type(surface_t) :: faces(6)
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
            type is(curve_t)
                if(mode==2)return
                if(mode==1)edges(i)=g
            type is(surface_t)
                if(mode/=2)return
                faces(i)=g
            class default
                return
            end select
        end do
        select case(mode)
        case(1)
            allocate(surface_t::geometry)
            select type(geometry)
            type is(surface_t)
                call geometry%fill(edges,error,auto_arrange,anchor,side_sources,side_axes)
                issue=geometry%err
            end select
        case(2)
            allocate(volume_t::geometry)
            select type(geometry)
            type is(volume_t)
                call geometry%fill(faces,error,auto_arrange,anchor,side_sources,side_axes)
                issue=geometry%err
            end select
        case default  ! Fillet or chamfer
            if(present(corners))then
                vertices=corners
            else
                vertices=[corner]
            end if
            allocate(curve_t::geometry)
            select type(geometry)
            type is(curve_t)
                select type(profile=>objects(refs(1))%geometry)
                type is(curve_t)
                    if(mode==3)then
                        call geometry%fillet(profile,vertices,length,error,trim_points)
                    else
                        call geometry%chamfer(profile,vertices,length,error,second_distance,trim_points)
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
        call catalog%publish(output,[trim(name)],kind,created,error,operation=trim(boundary_label(mode)))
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
        type is(curve_t)
            vertices=g%corners()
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
                type is(curve_t)
                    call sample_corner_outline(g,o%points,o%counts(1))
                end select
            end if
        end associate
    end subroutine
    subroutine sample_corner_outline(curve,points,count)
        type(curve_t),intent(in) :: curve
        real(rk),allocatable,intent(out) :: points(:,:)
        integer,intent(out) :: count
        integer :: i,j,k,degree,n,m,samples_per_span
        real(rk),allocatable :: knots(:),parameters(:),xyz(:,:)
        degree=curve%degree()
        samples_per_span=merge(1,12,degree==1)
        n=curve%control_count()
        knots=curve%knots()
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
        xyz=curve%evaluate(parameters)
        allocate(points(3,count),source=0.0_rk)
        points(:size(xyz,2),:)=transpose(xyz)
    end subroutine
end module
