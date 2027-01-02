! Native Core operations produce a detached candidate. Only complete, validated
! batches enter the catalog, with one shared undo record and the source retained.
module forcad_studio_geometry_fit
    use, intrinsic :: iso_fortran_env, only: int64
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
    use fordebug, only: debug
    use forcad_core, only: curve,surface,volume,rk,splines
    use forcad_studio_document, only: studio_document_t
    use forcad_studio_patch, only: patch_inspection,studio_native_patch
    use forcad_studio_scene, only: refresh_studio_scene,copy_studio_material
    use forcad_studio_system_memory, only: operation_memory_budget
    use forcad_studio_labels, only: integer_text
    implicit none(type,external)
    private

    public :: bezier_output_count,publish_bezier,publish_fit

contains

    subroutine bezier_output_count(document,rank,id,element,n,error,shape_uvw)
        type(studio_document_t), intent(in) :: document
        integer, intent(in) :: rank,id,element
        integer, intent(out) :: n
        character(:),allocatable,intent(out) :: error
        type(patch_inspection) :: patch
        integer,optional,intent(out) :: shape_uvw(3)
        integer :: axis,spans
        integer(int64) :: support,budget

        n=0
        error='Choose an existing patch and a valid Bézier element.'
        if(rank<1.or.rank>3.or.element<0)return
        if(.not.document%has_patch(rank,id))return
        call document%patches%inspect(rank,id,patch,0,huge(1),0,0)
        if(.not.patch%valid)return
        n=1
        if(present(shape_uvw))shape_uvw=1
        do axis=1,rank
            spans=splines%active_span_count(patch%axes(axis)%knots,patch%control_counts(axis),patch%degree(axis))
            if(spans<1)return
            if(n>huge(n)/spans)return
            if(present(shape_uvw))shape_uvw(axis)=spans
            n=n*spans
        end do
        if(element>n)return
        if(element>0)n=1
        error='The Bézier output exceeds the available patch or memory capacity. Select a single element.'
        if(n>huge(n)-document%patches%patch_count(rank))return
        support=product(int(patch%degree(:rank),int64)+1_int64)
        ! Core pieces, staged objects and newly owned catalog entries coexist.
        budget=operation_memory_budget()/n
        if(support>(budget-4096_int64)/(3_int64*(patch%coordinate_count+1)*storage_size(0.0_rk)/8))return
        error=''
    end subroutine bezier_output_count

    subroutine publish_bezier(document,rank,id,element,first,last,error,issue)
        type(studio_document_t), intent(inout) :: document
        integer, intent(in) :: rank,id,element
        integer, intent(out) :: first,last
        character(:),allocatable,intent(out) :: error
        type(debug),intent(out) :: issue
        type(studio_native_patch),allocatable :: batch(:)
        type(curve),allocatable :: curves(:)
        type(surface),allocatable :: surfaces(:)
        type(volume),allocatable :: volumes(:)
        class(*),allocatable :: source
        character(:),allocatable :: base,names(:)
        integer :: n,i,kind,status,shape_uvw(3),ordinal,axis,position

        first=0
        last=0
        call bezier_output_count(document,rank,id,element,n,error,shape_uvw)
        if(len(error)>0)return
        base=document%patches%patch_name(rank,id)//' · Bézier '
        error='Insufficient memory for Bézier decomposition.'
        allocate(batch(n),stat=status)
        if(status/=0)return
        allocate(character(len(base)+12)::names(n),stat=status)
        if(status/=0)return
        call document%patches%copy_geometry(rank,id,source)
        error='Unable to read the selected geometry.'
        if(.not.allocated(source))return
        select type(source)
        type is(curve)
            if(element>0)then
                allocate(curves(1))
                call source%bezier(element,curves(1),diagnostic=issue)
            else
                call source%bezier(curves,diagnostic=issue)
            end if
            if(issue%ok.and.size(curves)==n)then
                do i=1,n
                    allocate(batch(i)%geometry,source=curves(i))
                end do
            end if
        type is(surface)
            if(element>0)then
                allocate(surfaces(1))
                call source%bezier(element,surfaces(1),diagnostic=issue)
            else
                call source%bezier(surfaces,diagnostic=issue)
            end if
            if(issue%ok.and.size(surfaces)==n)then
                do i=1,n
                    allocate(batch(i)%geometry,source=surfaces(i))
                end do
            end if
        type is(volume)
            if(element>0)then
                allocate(volumes(1))
                call source%bezier(element,volumes(1),diagnostic=issue)
            else
                call source%bezier(volumes,diagnostic=issue)
            end if
            if(issue%ok.and.size(volumes)==n)then
                do i=1,n
                    allocate(batch(i)%geometry,source=volumes(i))
                end do
            end if
        class default
            return
        end select
        if(.not.issue%ok)then
            error=trim(issue%get_message())
            return
        end if
        if(.not.allocated(batch(n)%geometry))return
        do i=1,n
            names(i)=base//integer_text(merge(element,i,element>0))
        end do
        call document%patches%publish(batch,names,kind,last,error,operation='Bézier extraction')
        if(len(error)>0)return
        first=last-n+1
        call refresh_studio_scene(document%scene,catalog=document%patches)
        do i=first,last
            call copy_studio_material(document%scene,rank,id,i)
            if(rank/=3)cycle
            ! Core enumerates spans with U fastest. Interior cuts inherit the
            ! body finish, even when extracting just one element.
            ordinal=merge(element-1,i-first,element>0)
            associate(faces=>document%scene%catalog(rank)%entries(i)%face_ids)
                do axis=1,3
                    position=mod(ordinal,shape_uvw(axis))
                    if(position>0)faces(2*axis-1)=0
                    if(position<shape_uvw(axis)-1)faces(2*axis)=0
                    ordinal=ordinal/shape_uvw(axis)
                end do
            end associate
        end do
    end subroutine publish_bezier

    subroutine publish_fit(document,rank,id,rational,parameters,points,counts,created,residual,error,issue, &
            max_iterations,tolerance,regularization,damping,weight_regularization)
        type(studio_document_t), intent(inout) :: document
        integer, intent(in) :: rank,id,counts(:)
        logical, intent(in) :: rational
        real(rk),contiguous,intent(in) :: parameters(:,:),points(:,:)
        integer, intent(out) :: created
        real(rk), intent(out) :: residual
        character(:),allocatable,intent(out) :: error
        type(debug),intent(out) :: issue
        integer,optional,intent(in) :: max_iterations
        real(rk),optional,intent(in) :: tolerance,regularization,damping,weight_regularization
        type(studio_native_patch) :: batch(1)
        type(patch_inspection) :: patch
        real(rk),allocatable :: sampled(:,:)
        integer :: i,n,kind
        character(:),allocatable :: label,operation

        created=0
        residual=0.0_rk
        error='Choose an existing patch as a fitting basis.'
        if(rank<1.or.rank>3)return
        if(.not.document%has_patch(rank,id))return
        call document%patches%inspect(rank,id,patch,0,0,0,0)
        if(.not.patch%valid)return
        error='Use one parameter and point row for each sample of the requested grid, matching the source dimensions.'
        if(size(counts)/=rank.or.any(counts<1))return
        n=1
        do i=1,rank
            if(n>huge(n)/counts(i))return
            n=n*counts(i)
        end do
        if(any(shape(parameters)/=[n,rank]).or.any(shape(points)/=[n,patch%coordinate_count]))return
        if(any(counts<patch%control_counts(:rank)))then
            error='Provide at least as many samples as controls along each parameter direction.'
            return
        end if
        ! Dense QR is the fallback for an ill-conditioned banded solve.
        error='The fit exceeds available memory. Use fewer samples or a smaller basis.'
        if(patch%control_count>operation_memory_budget()/n/(3_int64*storage_size(0.0_rk)/8))return
        call document%patches%copy_geometry(rank,id,batch(1)%geometry)
        if(.not.allocated(batch(1)%geometry))return
        select type(g=>batch(1)%geometry)
        type is(curve)
            if(rational)then
                call g%fit_nurbs(parameters(:,1),points,counts(1),max_iterations,tolerance,regularization,damping,weight_regularization)
            else
                call g%fit_bspline(parameters(:,1),points,counts(1))
            end if
            issue=g%err
            if(issue%ok)sampled=g%evaluate(parameters(:,1))
        type is(surface)
            if(rational)then
                call g%fit_nurbs(parameters,points,counts,max_iterations,tolerance,regularization,damping,weight_regularization)
            else
                call g%fit_bspline(parameters,points,counts)
            end if
            issue=g%err
            if(issue%ok)sampled=g%evaluate(parameters)
        type is(volume)
            if(rational)then
                call g%fit_nurbs(parameters,points,counts,max_iterations,tolerance,regularization,damping,weight_regularization)
            else
                call g%fit_bspline(parameters,points,counts)
            end if
            issue=g%err
            if(issue%ok)sampled=g%evaluate(parameters)
        class default
            return
        end select
        if(.not.issue%ok)then
            error=trim(issue%get_message())
            return
        end if
        error='The fitted geometry could not be evaluated at the sample parameters.'
        if(any(shape(sampled)/=shape(points)))return
        if(.not.all(ieee_is_finite(sampled)))return
        do i=1,n
            residual=max(residual,norm2(sampled(i,:)-points(i,:)))
        end do
        if(.not.ieee_is_finite(residual))return
        operation=merge('NURBS fit   ','B-spline fit',rational)
        label=document%patches%patch_name(rank,id)//' · '//trim(operation)
        call document%patches%publish(batch,[label],kind,created,error,operation=trim(operation))
        if(len(error)>0)return
        call refresh_studio_scene(document%scene,catalog=document%patches)
        call copy_studio_material(document%scene,rank,id,created)
    end subroutine publish_fit

end module forcad_studio_geometry_fit
