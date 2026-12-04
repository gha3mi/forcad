module studio_boundary_operations
    use forcad, only: rk,nurbs_curve,nurbs_surface,nurbs_volume,fillet_corner,chamfer_corner
    use studio_forcad_transforms, only: studio_native_patch
    use studio_single_patch, only: studio_patch_catalog,publish_native_patches
    use studio_selection, only: selection_target_t
    use studio_construction, only: resolve_construction_profile,profile_dimension
    implicit none(type,external)
    private
    public :: boundary_action,boundary_label,boundary_input_count,boundary_input_rank,stage_boundary_feature,publish_boundary_feature
    character(12),parameter :: boundary_action(4)=[character(12)::'fill_surface','fill_volume','fillet','chamfer']
    character(16),parameter :: boundary_label(4)=[character(16)::'Fill surface','Fill volume','Fillet corner','Chamfer corner']
    integer,parameter :: boundary_input_count(4)=[4,6,1,1],boundary_input_rank(4)=[1,2,1,1]
contains
    subroutine stage_boundary_feature(mode,objects,refs,corner,length,output,error)
        integer,intent(in) :: mode,refs(:),corner
        real(rk),intent(in) :: length
        type(studio_native_patch),intent(in) :: objects(:)
        type(studio_native_patch),intent(out) :: output
        character(:),allocatable,intent(out) :: error
        type(nurbs_curve) :: edges(4),curve
        type(nurbs_surface) :: faces(6),surface
        type(nurbs_volume) :: volume
        integer :: i
        error='Choose a boundary construction.'
        if(mode<1.or.mode>4)return
        error='Choose the required number of source patches in boundary order.'
        if(size(refs)/=boundary_input_count(mode).or.any(refs<1).or.any(refs>size(objects)))return
        do i=1,size(refs)
            if(.not.allocated(objects(refs(i))%geometry))return
            select type(g=>objects(refs(i))%geometry)
            type is(nurbs_curve)
                if(mode==2)return
                edges(i)=g
            type is(nurbs_surface)
                if(mode/=2)return
                faces(i)=g
            class default
                return
            end select
        end do
        select case(mode)
        case(1)
            call surface%fill_boundary(edges)
            error='Fill requires four compatible oriented curves with matching endpoints in U−, U+, V−, V+ order.'
            if(.not.surface%err%ok.or..not.surface%is_valid())return
            allocate(output%geometry,source=surface)
        case(2)
            call volume%fill_boundary(faces)
            error='Fill requires six compatible oriented faces sharing the same boundary curves in U−, U+, V−, V+, W−, W+ order.'
            if(.not.volume%err%ok.or..not.volume%is_valid())return
            allocate(output%geometry,source=volume)
        case(3,4)
            if(mode==3)then
                curve=fillet_corner(edges(1),corner,length)
            else
                curve=chamfer_corner(edges(1),corner,length)
            end if
            error='Choose an interior vertex of a planar degree-one polyline and a positive size that fits both segments.'
            if(.not.curve%err%ok.or..not.curve%is_valid())return
            allocate(output%geometry,source=curve)
        case default
            return
        end select
        error=''
    end subroutine

    subroutine publish_boundary_feature(catalog,mode,targets,corner,length,name,kind,created,error)
        type(studio_patch_catalog),intent(inout) :: catalog
        integer,intent(in) :: mode,corner
        type(selection_target_t),intent(in) :: targets(:)
        real(rk),intent(in) :: length
        character(*),intent(in) :: name
        integer,intent(out) :: kind,created
        character(:),allocatable,intent(out) :: error
        type(studio_native_patch) :: sources(size(targets)),output(1)
        integer :: i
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
        call stage_boundary_feature(mode,sources,[(i,i=1,size(targets))],corner,length,output(1),error)
        if(len(error)>0)return
        call publish_native_patches(output,[trim(name)],kind,created,error,operation=trim(boundary_label(mode)),catalog=catalog)
    end subroutine
end module
