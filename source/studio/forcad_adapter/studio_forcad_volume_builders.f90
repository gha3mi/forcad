module studio_forcad_volume_builders
    use forcad, only: coordinate_frame, radial_volume_station, radial_sector_count, &
        radial_core_count, build_radial_volume, nurbs_multipatch_volume, multipatch_connection
    use fordebug, only: debug,debug_error
    use studio_forcad_assembly, only: multipatch_join
    use studio_forcad_transforms, only: studio_native_patch
    implicit none(type, external)
    private
    public :: radial_volume_station, radial_sector_count, stage_radial_volume

contains

    subroutine stage_radial_volume(levels,patches,names,joins,error,frame,diagnostic)
        type(debug),optional,intent(out) :: diagnostic
        type(coordinate_frame),optional,intent(in) :: frame
        type(radial_volume_station), intent(in) :: levels(:)
        type(studio_native_patch), allocatable, intent(out) :: patches(:)
        character(96), allocatable, intent(out) :: names(:)
        type(multipatch_join), allocatable, intent(out) :: joins(:)
        character(:), allocatable, intent(out) :: error
        type(nurbs_multipatch_volume) :: solid
        type(multipatch_connection) :: connection
        integer, allocatable :: ids(:,:)
        integer :: i,span,section,id

        call build_radial_volume(levels,solid,ids,error,frame)
        if (solid%err%ok.and.solid%get_npatch()<2) then
            call solid%err%set(code=2032,category='workspace',location='build_curved_volume',severity=debug_error, &
                message='A curved multipatch needs at least two volume patches.', &
                suggestion='Add a span or select a second adjacent sector.')
            error=trim(solid%err%get_message())
        end if
        if (present(diagnostic)) diagnostic=solid%err
        if (.not.solid%err%ok) return
        allocate(patches(solid%get_npatch()),names(solid%get_npatch()),joins(solid%get_nconnection()))
        do span=1,size(ids,2)
            do section=1,size(ids,1)
                id=ids(section,span)
                if (id==0) cycle
                allocate(patches(id)%geometry,source=solid%get_patch(id))
                if (section<=radial_core_count) then
                    write(names(id),'(a,i0,a,i0)') 'Span ',span,' · Core ',section
                else
                    write(names(id),'(a,i0,a,i0)') 'Span ',span,' · Sector ',section-radial_core_count
                end if
            end do
        end do
        do i=1,size(joins)
            connection=solid%get_connection(i)
            joins(i)=multipatch_join(patch_a=connection%get_patch_a(),side_a=connection%get_side_a(), &
                patch_b=connection%get_patch_b(),side_b=connection%get_side_b(),flip=connection%is_flipped([1,2]))
        end do
    end subroutine stage_radial_volume
end module studio_forcad_volume_builders
