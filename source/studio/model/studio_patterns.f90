module studio_patterns
    use, intrinsic :: iso_fortran_env, only: int64
    use, intrinsic :: iso_c_binding, only: c_double
    use forcad, only: rk,geometry_pattern,mirror_copy,linear_pattern,circular_pattern,pattern_step,pattern_extent,pattern_full, &
        pattern_placement,pattern_transform,pattern_join
    use fordebug, only: debug,debug_error
    use studio_system_memory, only: operation_memory_budget
    use studio_dimensions, only: dimension_edit,apply_design_change,store_design_change,read_design_geometry
    use studio_history_storage,only: history_blob,release_history_blob
    use studio_single_patch,only: patch_history_project
    use studio_document, only: studio_document_t,record_document_merge,document_mesh_count
    use studio_edit_history, only: document_undo_stamp
    use studio_selection, only: selection_target_t,selection_patch,selection_assembly
    use studio_project_merge, only: merge_targets,collect_merge_targets,unique_assembly_name
    use studio_construction_draft, only: construction_draft,prepare_draft,outline_resolution
    use studio_single_patch, only: copy_single_patch_geometry,publish_native_patches,single_patch_revision,studio_patch_resolution
    use studio_multipatch, only: inspect_multipatch,multipatch_join
    use studio_multipatch_collection, only: count_multipatches,append_staged_groups
    use studio_scene, only: refresh_studio_scene,copy_studio_material
    use studio_presentation_text, only: integer_text,number_text
    implicit none(type,external)
    private
    public :: pattern_parameter_value
    public :: geometry_pattern,pattern_geometry,mirror_copy,linear_pattern,circular_pattern,pattern_names
    public :: pattern_step,pattern_extent,pattern_full,prepare_pattern_draft,publish_pattern_draft,stale_pattern
    character(16),parameter :: pattern_names(3)=[character(16)::'Mirror','Linear pattern','Circular pattern']
    interface pattern_geometry
        module procedure pattern_one,pattern_selection
    end interface
contains
    subroutine pattern_one(document,target,pattern,added,error,diagnostic,failed_copy,parameter)
        character(*),optional,intent(in) :: parameter
        type(debug),optional,intent(out) :: diagnostic
        integer,optional,intent(out) :: failed_copy
        type(studio_document_t),intent(inout) :: document
        type(selection_target_t),intent(in) :: target
        type(geometry_pattern),intent(in) :: pattern
        type(selection_target_t),allocatable,intent(out) :: added(:)
        character(:),allocatable,intent(out) :: error
        call pattern_selection(document,[target],pattern,added,error,diagnostic,failed_copy,parameter)
    end subroutine

    subroutine pattern_selection(document,targets,pattern,added,error,diagnostic,failed_copy,parameter)
        character(*),optional,intent(in) :: parameter
        type(debug),optional,intent(out) :: diagnostic
        integer,optional,intent(out) :: failed_copy
        type(studio_document_t),intent(inout) :: document
        type(selection_target_t),intent(in) :: targets(:)
        type(geometry_pattern),intent(in) :: pattern
        type(selection_target_t),allocatable,intent(out) :: added(:)
        character(:),allocatable,intent(out) :: error
        type(construction_draft) :: draft
        call stage_pattern(document,targets,pattern,draft,error,diagnostic,failed_copy,.false.,parameter)
        if(len(error)==0)call publish_pattern_draft(document,draft,added,error,diagnostic)
    end subroutine

    subroutine prepare_pattern_draft(document,targets,pattern,draft,error,diagnostic,failed_copy,parameter)
        character(*),optional,intent(in) :: parameter
        type(debug),optional,intent(out) :: diagnostic
        integer,optional,intent(out) :: failed_copy
        type(studio_document_t),intent(in) :: document
        type(selection_target_t),intent(in) :: targets(:)
        type(geometry_pattern),intent(in) :: pattern
        type(construction_draft),allocatable,intent(out) :: draft
        character(:),allocatable,intent(out) :: error
        type(construction_draft),allocatable :: candidate
        allocate(candidate)
        call stage_pattern(document,targets,pattern,candidate,error,diagnostic,failed_copy,.true.,parameter)
        if(len(error)>0)return
        candidate%names=candidate%pattern%names
        candidate%assembly=''
        call prepare_draft(candidate,[multipatch_join::],[logical::],error)
        if(len(error)>0)return
        candidate%summary=trim(pattern_names(pattern%mode))//' · '//integer_text(candidate%pattern%source_count)// &
            trim(merge(' source ',' sources',candidate%pattern%source_count==1))//', '//integer_text(size(candidate%pattern%added))// &
            trim(merge(' new object ',' new objects',size(candidate%pattern%added)==1))
        select case(pattern%mode)
        case(linear_pattern)
            candidate%summary=candidate%summary//' · step '//vector_text(candidate%pattern%step)//' (model units)'
        case(circular_pattern)
            candidate%summary=candidate%summary//' · '//number_text(real(candidate%pattern%step_angle,c_double))// &
                '° per copy about '//vector_text(pattern%direction)//' through '//vector_text(pattern%origin)
        case default
            candidate%summary=candidate%summary//' · normal '//vector_text(pattern%direction)//' through '//vector_text(pattern%origin)
        end select
        call move_alloc(candidate,draft)
    end subroutine

    function vector_text(value) result(text)
        real(rk),intent(in) :: value(3)
        character(:),allocatable :: text
        text='('//number_text(real(value(1),c_double))//', '//number_text(real(value(2),c_double))//', '// &
            number_text(real(value(3),c_double))//')'
    end function

    subroutine pattern_parameter_value(document,input,circular,value,error)
        type(studio_document_t),intent(in) :: document
        character(*),intent(in) :: input
        logical,intent(in) :: circular
        real(rk),intent(out) :: value
        character(:),allocatable,intent(out) :: error
        character(:),allocatable :: key
        logical :: found
        integer :: id,powers(2)

        error='Choose a Length parameter for the distance or an Angle parameter for the rotation.'
        if(.not.allocated(document%patches%design))return
        key=trim(adjustl(input))
        if(index(key,'=')==1)key=trim(adjustl(key(2:)))
        associate(design=>document%patches%design)
            if(design%unit/=document%model_unit)return
            id=design%model%id(key)
            call design%model%read_parameter(id,value,found,powers)
            if(.not.found)return
        end associate
        if(any(powers/=merge([0,1],[1,0],circular)))return
        if(circular)value=value*(180.0_rk/acos(-1.0_rk))
        error=''
    end subroutine

    subroutine stage_pattern(document,targets,pattern,draft,error,diagnostic,failed_copy,outline,parameter)
        character(*),optional,intent(in) :: parameter
        logical,intent(in) :: outline
        type(debug),optional,intent(out) :: diagnostic
        integer,optional,intent(out) :: failed_copy
        type(studio_document_t),intent(in) :: document
        type(selection_target_t),intent(in) :: targets(:)
        type(geometry_pattern),intent(in) :: pattern
        type(construction_draft),intent(out) :: draft
        character(:),allocatable,intent(out) :: error
        type(merge_targets) :: mask
        type(pattern_transform) :: placement
        type(debug) :: issue
        integer(int64) :: bytes
        integer,allocatable :: position(:,:),sources(:,:),assembly_ids(:),indices(:)
        integer :: i,j,rank,id,k,n,objects,groups,copy,slot,group,object,base(3),counts(3),next_id(3),width,stat,prior
        real(rk) :: matrix(3,3),pivot(3),offset(3)
        character(:),allocatable :: suffix,label
        if(present(failed_copy))failed_copy=0
        allocate(draft%pattern)
        associate(batch=>draft%pattern)
            if(present(parameter))then
                if(len_trim(parameter)>0)then
                    batch%parameter=trim(adjustl(parameter))
                    if(index(batch%parameter,'=')==1)batch%parameter=trim(adjustl(batch%parameter(2:)))
                end if
            end if
            batch%request=pattern
            batch%document_revision=document%document_revision
            call pattern_placement(pattern,1,matrix,batch%step,pivot,error,batch%step_angle,issue,placement)
            if(.not.issue%ok)then
                call report_copy(1)
                return
            end if
            if(size(targets)==0.or.any(targets%category/=selection_patch.and.targets%category/=selection_assembly))then
                call pattern_error(2017,'The pattern has no usable source selection.', &
                    'Select one or more whole patches or multipatches.',error,diagnostic)
                return
            end if
            call collect_merge_targets(document,targets,mask,error)
            if(len(error)>0)then
                if(present(diagnostic))call diagnostic%set(code=2018,category='workspace',location='pattern_selection', &
                    message=error,suggestion='Select the source objects again.',severity=debug_error)
                return
            end if
            prior=count_multipatches(document%multipatches)
            do i=1,prior
                if(.not.mask%assemblies(i))cycle
                associate(def=>document%multipatches%groups(i)%definition)
                    mask%selected_patches(def%members,def%kind)=.false.
                end associate
            end do
            n=count(mask%patches)
            groups=count(mask%assemblies)
            if(allocated(batch%parameter))then
                if(groups/=0)then
                    error='Link patterns on independent patches before assembling them, or use fixed spacing for whole multipatches.'
                    return
                end if
                if(pattern%mode==mirror_copy.or.pattern%spacing==pattern_full)then
                    error='Link the distance or angle for Step or Total spacing.'
                    return
                end if

                if(.not.allocated(document%patches%design))then
                    error='Define a Length or Angle parameter in Model → Parameters first.'
                    return
                end if
                if(int(n,int64)*(int(pattern%copies,int64)+1)>huge(1)-document%patches%design%model%definition_count())then
                    call storage_error()
                    return
                end if
            end if
            objects=groups+count(mask%selected_patches)
            counts=count(mask%patches,dim=1)
            base=[(document%patches%patch_count(i),i=1,3)]
            if(int(max(n,objects),int64)*pattern%copies>huge(1)-1.or. &
                any(base+int(counts,int64)*pattern%copies>huge(1)-1).or.prior+int(groups,int64)*pattern%copies>huge(1)-1)then
                call storage_error()
                return
            end if
            allocate(position(size(mask%patches,1),3),source=0)
            allocate(sources(2,n))
            assembly_ids=pack([(i,i=1,prior)],mask%assemblies)
            k=0
            width=0
            do rank=1,3
                do id=1,base(rank)
                    if(.not.mask%patches(id,rank))cycle
                    k=k+1
                    position(id,rank)=k
                    sources(:,k)=[rank,id]
                    width=max(width,len(document%patches%patch_name(rank,id)))
                end do
            end do
            ! Reject impossible requests before allocating the batch, including the outline grids.
            bytes=int(n,int64)*(int(width,int64)+32+6*storage_size(0)/8)+int(objects,int64)*storage_size(targets(1))/8
            if(outline)bytes=bytes+sum(int(counts,int64)*outline_resolution**[1,2,3])*3*(storage_size(0.0_rk)/8)
            if(bytes>operation_memory_budget()/pattern%copies)then
                call storage_error()
                return
            end if
            allocate(draft%patches(n*pattern%copies),stat=stat)
            if(stat==0)allocate(batch%patch_ids(3,n*pattern%copies),stat=stat)
            if(stat==0)allocate(batch%resolutions(3,n*pattern%copies),stat=stat)
            if(stat==0)allocate(batch%added(objects*pattern%copies),stat=stat)
            if(stat==0)allocate(batch%groups%groups(groups*pattern%copies),stat=stat)
            if(stat==0)allocate(character(width+32)::batch%names(size(draft%patches)),stat=stat)
            if(stat/=0)then
                call storage_error()
                return
            end if
            label=trim(pattern_names(pattern%mode))
            batch%source_count=objects
            group=0
            object=0
            next_id=base
            draft%stamp=document_undo_stamp(document)
            do copy=1,pattern%copies
                if(copy>1)then
                    call pattern_placement(pattern,copy,matrix,offset,pivot,error,diagnostic=issue,prepared=placement)
                    if(.not.issue%ok)then
                        call report_copy(copy)
                        return
                    end if
                end if
                suffix=' · '//label//' '//integer_text(copy)
                do k=1,n
                    rank=sources(1,k)
                    id=sources(2,k)
                    if(copy==1.and.allocated(batch%parameter))then
                        if(document%patches%linked_feature(rank,id)==0)then
                            error='Choose linked source features, or enter a fixed distance or angle.'
                            return
                        end if
                    end if
                    slot=(copy-1)*n+k
                    next_id(rank)=next_id(rank)+1
                    batch%patch_ids(:,slot)=[rank,id,next_id(rank)]
                    batch%names(slot)=document%patches%patch_name(rank,id)//suffix
                    ! A linked commit gets the exact Core instances at publication.
                    ! Only interactive outlines need an earlier geometry copy.
                    if(outline.or..not.allocated(batch%parameter))then
                        call copy_single_patch_geometry(rank,id,draft%patches(slot)%geometry,catalog=document%patches)
                        if(.not.allocated(draft%patches(slot)%geometry))then
                            call pattern_error(2019,'The source geometry is unavailable.', &
                                'Select an existing patch or multipatch.',error,diagnostic)
                            return
                        end if
                        call placement%apply(draft%patches(slot)%geometry,issue)
                        if(.not.issue%ok)then
                            call report_copy(copy)
                            return
                        end if
                    end if
                    if(copy==1)then
                        batch%resolutions(:,slot)=studio_patch_resolution(rank,id,catalog=document%patches)
                    else
                        batch%resolutions(:,slot)=batch%resolutions(:,k)
                    end if
                    if(.not.mask%selected_patches(id,rank))cycle
                    object=object+1
                    batch%added(object)=selection_target_t(selection_patch,next_id(rank),rank)
                end do
                do k=1,size(assembly_ids)
                    i=assembly_ids(k)
                    group=group+1
                    associate(entry=>batch%groups%groups(group),original=>document%multipatches%groups(i)%definition)
                        rank=original%kind
                        entry%definition=original
                        entry%definition%name=unique_assembly_name(original%name//suffix,document%multipatches, &
                            batch%groups%groups(:group-1)%definition)
                        indices=(copy-1)*n+position(original%members,rank)
                        entry%definition%members=batch%patch_ids(3,indices)
                        if(allocated(entry%definition%joins))then
                            do j=1,size(entry%definition%joins)
                                associate(join=>entry%definition%joins(j))
                                    join%patch_a=batch%patch_ids(3,(copy-1)*n+position(join%patch_a,rank))
                                    join%patch_b=batch%patch_ids(3,(copy-1)*n+position(join%patch_b,rank))
                                    call pattern_join(pattern%mode,rank,join%side_a,join%side_b,join%reparameterization)
                                end associate
                            end do
                        end if
                        call inspect_multipatch(entry%definition,entry%validation,entry%native,draft%patches(indices), &
                            patch_ids=entry%definition%members)
                        if(.not.entry%validation%valid)then
                            issue=entry%validation%diagnostic
                            if(issue%ok)then
                                error=entry%validation%message
                                if(present(failed_copy))failed_copy=copy
                            else
                                call report_copy(copy)
                            end if
                            return
                        end if
                    end associate
                    object=object+1
                    batch%added(object)=selection_target_t(selection_assembly,prior+group)
                end do
            end do
        end associate
        error=''
    contains
        subroutine report_copy(index)
            integer,intent(in) :: index
            if(present(failed_copy))failed_copy=index
            if(present(diagnostic))diagnostic=issue
            error='Copy '//integer_text(index)//'. '//trim(issue%get_message())
        end subroutine

        subroutine storage_error()
            call pattern_error(2020,'The pattern exceeds the available geometry storage.', &
                'Select fewer sources or reduce the number of copies.',error,diagnostic)
        end subroutine
    end subroutine

    subroutine pattern_error(code,message,suggestion,error,diagnostic)
        integer,intent(in) :: code
        character(*),intent(in) :: message,suggestion
        character(:),allocatable,intent(out) :: error
        type(debug),optional,intent(out) :: diagnostic
        type(debug) :: issue
        call issue%set(code=code,category='workspace',location='pattern_selection',message=message, &
            suggestion=suggestion,severity=debug_error)
        if(present(diagnostic))diagnostic=issue
        error=trim(issue%get_message())
    end subroutine

    subroutine stale_pattern(error,diagnostic)
        character(:),allocatable,intent(out) :: error
        type(debug),optional,intent(out) :: diagnostic
        call pattern_error(2021,'The pattern no longer matches the current document.', &
            'Check the source selection and prepare the placement again.',error,diagnostic)
    end subroutine

    ! Use the existing multi-output patch history. No graph changes are made
    ! while dragging, only when the user commits the pattern.
    subroutine link_pattern(document,draft,edit,blob,error,diagnostic)
        type(studio_document_t),intent(inout) :: document
        type(construction_draft),intent(inout) :: draft
        type(dimension_edit),intent(out) :: edit
        type(history_blob),intent(out) :: blob
        character(:),allocatable,intent(out) :: error
        type(debug),optional,intent(out) :: diagnostic
        real(rk) :: value
        integer :: n,i,copy,k
        character(:),allocatable :: detail

        associate(batch=>draft%pattern,c=>document%patches)
            call pattern_parameter_value(document,batch%parameter,batch%request%mode==circular_pattern,value,error)
            if(len(error)>0)return
            edit%keep=c%design%model%definition_count()
            edit%pattern=batch%request
            edit%after=batch%parameter
            if(batch%request%mode==linear_pattern)then
                error='Use a nonzero Length for a linear pattern.'
                if(value==0)return
                edit%axis=batch%request%direction/value
            end if
            edit%pattern_ids=batch%patch_ids
            allocate(edit%outputs(size(draft%patches)))
            n=size(edit%outputs)/batch%request%copies
            do i=1,n
                edit%pattern_ids(2,i)=c%linked_feature(batch%patch_ids(1,i),batch%patch_ids(2,i))
                if(edit%pattern_ids(2,i)==0)then
                    call stale_pattern(error,diagnostic)
                    return
                end if
                do copy=1,batch%request%copies
                    k=(copy-1)*n+i
                    edit%outputs(k)=edit%keep+(i-1)*(batch%request%copies+1)+1+copy
                end do
            end do
            call apply_design_change(c%design,edit,.true.,error,diagnostic=diagnostic)
            if(len(error)>0)return
            do i=1,size(edit%outputs)
                call read_design_geometry(c%design,edit%outputs(i),batch%patch_ids(1,i),draft%patches(i),error)
                if(len(error)>0)exit
            end do
            if(len(error)==0)call store_design_change(edit,patch_history_project(c),blob,error)
            if(len(error)>0)call apply_design_change(c%design,edit,.false.,detail)
        end associate
    end subroutine

    subroutine publish_pattern_draft(document,draft,added,error,diagnostic)
        type(debug),optional,intent(out) :: diagnostic
        type(studio_document_t),intent(inout) :: document
        type(construction_draft),intent(inout) :: draft
        type(selection_target_t),allocatable,intent(out) :: added(:)
        character(:),allocatable,intent(out) :: error
        type(dimension_edit) :: edit
        type(history_blob) :: blob
        character(:),allocatable :: detail
        integer :: prior,i,j,rank,last,created
        character(:),allocatable :: label
        logical :: current
        current=allocated(draft%pattern)
        if(current)current=document%document_revision==draft%pattern%document_revision.and.document_undo_stamp(document)==draft%stamp
        if(.not.current)then
            call stale_pattern(error,diagnostic)
            return
        end if
        associate(batch=>draft%pattern)
            prior=count_multipatches(document%multipatches)
            label=trim(pattern_names(batch%request%mode))
            if(allocated(batch%parameter))then
                call link_pattern(document,draft,edit,blob,error,diagnostic)
                if(len(error)>0)return
            end if
            call publish_native_patches(draft%patches,batch%names,created,last,error,resolutions=batch%resolutions, &
                operation=label,catalog=document%patches)
            if(allocated(batch%parameter))then
                if(len(error)>0)then
                    call release_history_blob(blob)
                    call apply_design_change(document%patches%design,edit,.false.,detail)
                    return
                end if
                call document%patches%bind_dimensions(edit,blob)
            end if
            if(len(error)>0)return
            do i=1,size(batch%groups%groups)
                associate(entry=>batch%groups%groups(i))
                    rank=entry%definition%kind
                    entry%revisions=[(single_patch_revision(rank,entry%definition%members(j),catalog=document%patches), &
                        j=1,size(entry%definition%members))]
                end associate
            end do
            if(size(batch%groups%groups)>0)call append_staged_groups(document%multipatches,batch%groups)
            call record_document_merge(document,prior,document_mesh_count(document),label)
            call refresh_studio_scene(document%scene,catalog=document%patches)
            do i=1,size(batch%patch_ids,2)
                rank=batch%patch_ids(1,i)
                call copy_studio_material(document%scene,rank,batch%patch_ids(2,i),batch%patch_ids(3,i))
            end do
            call move_alloc(batch%added,added)
        end associate
        deallocate(draft%pattern)
    end subroutine
end module studio_patterns
