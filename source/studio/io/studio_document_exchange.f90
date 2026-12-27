module studio_document_exchange
    use studio_document, only: studio_document_t
    use fordebug, only: debug,debug_error
    use studio_forcad, only: studio_native_patch,native_patch_kind
    use studio_presentation_text, only: entity_name,integer_text
    use studio_single_patch, only: publish_native_patches
    use studio_exchange, only: read_studio_iges, export_studio_patch, export_studio_multipatch, missing_export_selection
    use studio_multipatch_collection, only: count_multipatches
    implicit none(type, external)
    private

    public :: iges_import,read_iges_import,publish_iges_import,export_document_geometry

    type :: iges_import
        character(:),allocatable :: path,directory,error
        integer :: model_unit,skipped
        integer,allocatable :: source_unit
        logical :: needs_unit
        type(studio_native_patch),allocatable :: geometry(:)
        type(debug) :: issue
    end type

contains

    ! Decoding and unit conversion are independent of the live document.
    subroutine read_iges_import(data)
        class(*),optional,intent(inout) :: data
        select type(job=>data)
        type is(iges_import)
            call read_studio_iges(job%path,job%geometry,job%skipped,job%error,job%model_unit,job%source_unit, &
                job%needs_unit,job%directory,job%issue)
        end select
    end subroutine

    subroutine publish_iges_import(document,job,kind,patch_id,count,skipped,error,needs_source_unit,diagnostic)
        type(debug),optional,intent(out) :: diagnostic
        type(studio_document_t),intent(inout) :: document
        type(iges_import),intent(inout) :: job
        integer,intent(out) :: kind,patch_id,count,skipped
        character(:),allocatable,intent(out) :: error
        logical,optional,intent(out) :: needs_source_unit
        character(32),allocatable :: names(:)
        integer :: i

        kind=0
        patch_id=0
        count=0
        skipped=job%skipped
        if(present(needs_source_unit))needs_source_unit=job%needs_unit
        if(present(diagnostic))diagnostic=job%issue
        call move_alloc(job%error,error)
        if(len(error)>0)return
        allocate(names(size(job%geometry)))
        do i=1,size(job%geometry)
            names(i)='Imported '//entity_name(native_patch_kind(job%geometry(i)%geometry))//' '//integer_text(i)
        end do
        call publish_native_patches(job%geometry,names,kind,patch_id,error,catalog=document%patches)
        if(len(error)==0)then
            count=size(job%geometry)
        else if(present(diagnostic))then
            call diagnostic%set(code=2075,category='workspace',location='import_iges',message=error, &
                suggestion='Check the active project and the geometry in the source file.',severity=debug_error)
        end if
    end subroutine

    subroutine export_document_geometry(document,kind,patch_id,assembly_id,path,error,diagnostic)
        type(debug),optional,intent(out) :: diagnostic
        type(studio_document_t), intent(in) :: document
        integer, intent(in) :: kind,patch_id,assembly_id
        character(*), intent(in) :: path
        character(:), allocatable, intent(out) :: error

        if(assembly_id>0)then
            if(assembly_id>count_multipatches(document%multipatches))then
                call missing_export_selection(error,diagnostic)
                return
            end if
            associate(assembly=>document%multipatches%groups(assembly_id))
                if(allocated(assembly%native))then
                    call export_studio_multipatch(assembly%native,path,error,diagnostic)
                else if(.not.assembly%validation%diagnostic%ok)then
                    if(present(diagnostic))diagnostic=assembly%validation%diagnostic
                    error=trim(assembly%validation%diagnostic%get_message())
                else
                    call missing_export_selection(error,diagnostic)
                end if
            end associate
        else
            call export_studio_patch(kind,patch_id,path,error,model_unit=document%model_unit,catalog=document%patches,diagnostic=diagnostic)
        end if
    end subroutine export_document_geometry
end module studio_document_exchange
