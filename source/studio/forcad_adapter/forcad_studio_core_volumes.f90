module forcad_studio_core_volumes
    use forcad_core, only: frame_t => frame, radial_station, radial_sector_count, radial_core_count, &
        multipatch_volume_t => multipatch_volume, connection_t => connection
    use fordebug, only: debug,debug_error
    use forcad_studio_core_assembly, only: multipatch_join
    use forcad_studio_core_transforms, only: studio_native_patch
    implicit none(type, external)
    private
    public :: radial_station, radial_sector_count, stage_radial_volume

contains

    subroutine stage_radial_volume(levels,patches,names,joins,error,frame,diagnostic)
        type(debug),optional,intent(out) :: diagnostic
        type(frame_t),optional,intent(in) :: frame
        type(radial_station), intent(in) :: levels(:)
        type(studio_native_patch), allocatable, intent(out) :: patches(:)
        character(96), allocatable, intent(out) :: names(:)
        type(multipatch_join), allocatable, intent(out) :: joins(:)
        character(:), allocatable, intent(out) :: error
        type(multipatch_volume_t) :: solid
        type(connection_t) :: connection
        integer, allocatable :: ids(:,:)
        integer :: i,span,section,id

        call solid%radial(levels,ids,error,frame)
        if (solid%err%ok.and.solid%patch_count()<2) then
            call solid%err%set(code=2032,category='workspace',location='build_curved_volume',severity=debug_error, &
                message='A curved multipatch needs at least two volume patches.', &
                suggestion='Add a span or select a second adjacent sector.')
            error=trim(solid%err%get_message())
        end if
        if (present(diagnostic)) diagnostic=solid%err
        if (.not.solid%err%ok) return
        allocate(patches(solid%patch_count()),names(solid%patch_count()),joins(solid%connection_count()))
        do span=1,size(ids,2)
            do section=1,size(ids,1)
                id=ids(section,span)
                if (id==0) cycle
                allocate(patches(id)%geometry,source=solid%patch(id))
                if (section<=radial_core_count) then
                    write(names(id),'(a,i0,a,i0)') 'Span ',span,' · Core ',section
                else
                    write(names(id),'(a,i0,a,i0)') 'Span ',span,' · Sector ',section-radial_core_count
                end if
            end do
        end do
        do i=1,size(joins)
            connection=solid%connection(i)
            joins(i)=multipatch_join(patch_a=connection%patch_id_a(),side_a=connection%side_id_a(), &
                patch_b=connection%patch_id_b(),side_b=connection%side_id_b(),flip=connection%is_flipped([1,2]))
        end do
    end subroutine stage_radial_volume
end module forcad_studio_core_volumes
