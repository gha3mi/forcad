module studio_patterns
    use, intrinsic :: iso_fortran_env, only: int64
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
    use forcad, only: rk,nurbs_volume,axis_rotation,plane_reflection,opposite_side
    use studio_document, only: studio_document_t,record_document_merge,document_mesh_count
    use studio_geometry_operations, only: read_geometry_target
    use studio_forcad_transforms, only: affine_transform_t,transform_patch,studio_native_patch
    use studio_selection, only: selection_target_t,selection_patch,selection_assembly
    use studio_single_patch, only: copy_single_patch_geometry,publish_native_patches,single_patch_revision,studio_patch_resolution
    use studio_multipatch, only: inspect_multipatch
    use studio_multipatch_collection, only: count_multipatches,multipatch_collection,append_staged_groups
    use studio_scene, only: refresh_studio_scene,get_studio_material,set_studio_material
    use studio_presentation_text, only: integer_text
    implicit none(type,external)
    private
    public :: geometry_pattern,pattern_geometry,mirror_copy,linear_pattern,circular_pattern,pattern_names
    integer,parameter :: mirror_copy=1,linear_pattern=2,circular_pattern=3
    character(16),parameter :: pattern_names(3)=[character(16)::'Mirror','Linear pattern','Circular pattern']
    type :: geometry_pattern
        integer :: mode=0,copies=1
        real(rk) :: direction(3)=[1.0_rk,0.0_rk,0.0_rk],origin(3)=0,angle=0
    end type
contains
    subroutine pattern_geometry(document,target,pattern,added,error)
        type(studio_document_t),intent(inout) :: document
        type(selection_target_t),intent(in) :: target
        type(geometry_pattern),intent(in) :: pattern
        type(selection_target_t),allocatable,intent(out) :: added(:)
        character(:),allocatable,intent(out) :: error
        type(studio_native_patch),allocatable :: patches(:)
        type(multipatch_collection) :: staged
        type(affine_transform_t) :: transform
        character(:),allocatable :: names(:),label,name,suffix
        integer,allocatable :: members(:),resolutions(:,:),id_map(:)
        integer :: n,rank,group,prior,i,j,k,index,base,created,last,serial,stat,opacity,rgb(3)
        real(rk) :: matrix(3,3)
        logical :: ok
        error='Select a patch or a multipatch to copy.'
        if(target%category/=selection_patch.and.target%category/=selection_assembly)return
        group=merge(target%id,0,target%category==selection_assembly)
        if(target%id<1)return
        call read_geometry_target(document,target%rank,target%id,group,rank,members,name)
        n=size(members)
        if(n==0)return
        error='Choose a pattern with finite coordinates and a nonzero direction.'
        if(pattern%mode<1.or.pattern%mode>3.or..not.all(ieee_is_finite(pattern%direction)).or. &
            .not.all(ieee_is_finite(pattern%origin)).or.all(pattern%direction==0))return
        error='Enter the number of additional copies. Mirror makes one copy.'
        if(pattern%copies<1.or.(pattern%mode==mirror_copy.and.pattern%copies/=1))return
        if(pattern%mode==circular_pattern)then
            error='Enter a finite, nonzero angle between copies.'
            if(.not.ieee_is_finite(pattern%angle).or.pattern%angle==0)return
        end if
        prior=count_multipatches(document%multipatches)
        base=document%patches%patch_count(rank)
        error='The requested pattern exceeds the available geometry storage.'
        if(int(base,int64)+int(n,int64)*pattern%copies>huge(1)-1.or.int(prior,int64)+pattern%copies>huge(1)-1)return
        allocate(patches(n*pattern%copies),stat=stat)
        if(stat/=0)return
        allocate(resolutions(3,n*pattern%copies),stat=stat)
        if(stat/=0)return
        allocate(added(pattern%copies),stat=stat)
        if(stat/=0)return
        if(group>0)then
            allocate(id_map(base),source=0)
            do i=1,n
                id_map(members(i))=i
            end do
            allocate(staged%groups(pattern%copies))
        end if
        k=0
        do i=1,n
            k=max(k,len(document%patches%patch_name(rank,members(i))))
        end do
        allocate(character(k+32)::names(size(patches)))
        label=trim(pattern_names(pattern%mode))
        serial=0
        do i=1,pattern%copies
            transform%pivot=pattern%origin
            ok=.true.
            select case(pattern%mode)
            case(mirror_copy)
                call plane_reflection(pattern%direction,matrix,ok)
                transform%linear=matrix
            case(linear_pattern)
                transform%offset=i*pattern%direction
                ok=all(ieee_is_finite(transform%offset))
            case(circular_pattern)
                call axis_rotation(pattern%direction,real(i,rk)*modulo(pattern%angle,360.0_rk),matrix,ok)
                transform%linear=matrix
            case default
                ok=.false.
            end select
            error='The pattern transformation is outside the representable range.'
            if(.not.ok)return
            serial=serial+1
            suffix=' · '//label//' '//integer_text(serial)
            if(group>0)then
                do while(any([(document%multipatches%groups(j)%definition%name==name//suffix,j=1,prior)]))
                    serial=serial+1
                    suffix=' · '//label//' '//integer_text(serial)
                end do
            end if
            do j=1,n
                index=(i-1)*n+j
                names(index)=document%patches%patch_name(rank,members(j))//suffix
                call copy_single_patch_geometry(rank,members(j),patches(index)%geometry,catalog=document%patches)
                if(.not.allocated(patches(index)%geometry))then
                    error='The source geometry is unavailable.'
                    return
                end if
                if(.not.transform_patch(patches(index)%geometry,transform))return
                if(pattern%mode==mirror_copy.and.rank==3)then
                    select type(volume=>patches(index)%geometry)
                    type is(nurbs_volume)
                        volume=volume%reparameterize([-1,-2,-3])
                        if(.not.volume%err%ok)return
                    end select
                end if
                resolutions(:,index)=studio_patch_resolution(rank,members(j),catalog=document%patches)
            end do
            if(group==0)then
                added(i)=selection_target_t(selection_patch,base+i,rank)
                cycle
            end if
            associate(entry=>staged%groups(i))
                entry%definition=document%multipatches%groups(group)%definition
                entry%definition%name=name//suffix
                entry%definition%members=[(base+(i-1)*n+j,j=1,n)]
                if(allocated(entry%definition%joins))then
                    do j=1,size(entry%definition%joins)
                        associate(join=>entry%definition%joins(j))
                            join%patch_a=base+(i-1)*n+id_map(join%patch_a)
                            join%patch_b=base+(i-1)*n+id_map(join%patch_b)
                            if(pattern%mode==mirror_copy.and.rank==3)then
                                join%side_a=opposite_side(join%side_a)
                                join%side_b=opposite_side(join%side_b)
                            end if
                        end associate
                    end do
                end if
                call inspect_multipatch(entry%definition,entry%validation,entry%native,patches((i-1)*n+1:i*n), &
                    patch_ids=entry%definition%members)
                if(.not.entry%validation%valid)then
                    error=entry%validation%message
                    return
                end if
            end associate
            added(i)=selection_target_t(selection_assembly,prior+i)
        end do
        call publish_native_patches(patches,names,created,last,error,resolutions=resolutions,operation=label,catalog=document%patches)
        if(len(error)>0)return
        if(group>0)then
            do i=1,pattern%copies
                staged%groups(i)%revisions=[(single_patch_revision(rank,base+(i-1)*n+j,catalog=document%patches),j=1,n)]
            end do
            call append_staged_groups(document%multipatches,staged)
        end if
        call record_document_merge(document,prior,document_mesh_count(document),label)
        call refresh_studio_scene(document%scene,catalog=document%patches)
        do j=1,n
            call get_studio_material(document%scene,rank,members(j),rgb,opacity)
            do i=1,pattern%copies
                call set_studio_material(document%scene,rank,base+(i-1)*n+j,rgb,opacity)
            end do
        end do
    end subroutine
end module studio_patterns
