module studio_patterns
    use, intrinsic :: iso_fortran_env, only: int64
    use, intrinsic :: iso_c_binding, only: c_double
    use forcad, only: rk,geometry_pattern,mirror_copy,linear_pattern,circular_pattern,pattern_step,pattern_extent,pattern_full, &
        pattern_placement,apply_pattern_placement,pattern_join
    use studio_document, only: studio_document_t,record_document_merge,document_mesh_count
    use studio_edit_history, only: document_undo_stamp
    use studio_selection, only: selection_target_t,selection_patch,selection_assembly
    use studio_project_merge, only: merge_targets,collect_merge_targets,unique_assembly_name
    use studio_construction_draft, only: construction_draft,prepare_draft
    use studio_single_patch, only: copy_single_patch_geometry,publish_native_patches,single_patch_revision,studio_patch_resolution
    use studio_multipatch, only: inspect_multipatch,multipatch_join
    use studio_multipatch_collection, only: count_multipatches,append_staged_groups
    use studio_scene, only: refresh_studio_scene,get_studio_material,set_studio_material
    use studio_presentation_text, only: integer_text,number_text
    implicit none(type,external)
    private
    public :: geometry_pattern,pattern_geometry,mirror_copy,linear_pattern,circular_pattern,pattern_names
    public :: pattern_step,pattern_extent,pattern_full,prepare_pattern_draft,publish_pattern_draft
    character(16),parameter :: pattern_names(3)=[character(16)::'Mirror','Linear pattern','Circular pattern']
    interface pattern_geometry
        module procedure pattern_one,pattern_selection
    end interface
contains
    subroutine pattern_one(document,target,pattern,added,error)
        type(studio_document_t),intent(inout) :: document
        type(selection_target_t),intent(in) :: target
        type(geometry_pattern),intent(in) :: pattern
        type(selection_target_t),allocatable,intent(out) :: added(:)
        character(:),allocatable,intent(out) :: error
        call pattern_selection(document,[target],pattern,added,error)
    end subroutine

    subroutine pattern_selection(document,targets,pattern,added,error)
        type(studio_document_t),intent(inout) :: document
        type(selection_target_t),intent(in) :: targets(:)
        type(geometry_pattern),intent(in) :: pattern
        type(selection_target_t),allocatable,intent(out) :: added(:)
        character(:),allocatable,intent(out) :: error
        type(construction_draft) :: draft
        call stage_pattern(document,targets,pattern,draft,error)
        if(len(error)==0)call publish_pattern_draft(document,draft,added,error)
    end subroutine

    subroutine prepare_pattern_draft(document,targets,pattern,draft,error)
        type(studio_document_t),intent(in) :: document
        type(selection_target_t),intent(in) :: targets(:)
        type(geometry_pattern),intent(in) :: pattern
        type(construction_draft),allocatable,intent(out) :: draft
        character(:),allocatable,intent(out) :: error
        type(construction_draft),allocatable :: candidate
        allocate(candidate)
        call stage_pattern(document,targets,pattern,candidate,error)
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

    subroutine stage_pattern(document,targets,pattern,draft,error)
        type(studio_document_t),intent(in) :: document
        type(selection_target_t),intent(in) :: targets(:)
        type(geometry_pattern),intent(in) :: pattern
        type(construction_draft),intent(out) :: draft
        character(:),allocatable,intent(out) :: error
        type(merge_targets) :: mask
        integer,allocatable :: position(:,:),sources(:,:),assembly_ids(:),indices(:)
        integer :: i,j,rank,id,k,n,objects,groups,copy,slot,group,object,base(3),counts(3),next_id(3),width,stat,prior
        real(rk) :: matrix(3,3),pivot(3)
        character(:),allocatable :: suffix,label
        allocate(draft%pattern)
        associate(batch=>draft%pattern)
            batch%request=pattern
            call pattern_placement(pattern,1,matrix,batch%step,pivot,error,batch%step_angle)
            if(len(error)>0)return
            error='Select one or more patches or multipatches.'
            if(size(targets)==0.or.any(targets%category/=selection_patch.and.targets%category/=selection_assembly))return
            call collect_merge_targets(document,targets,mask,error)
            if(len(error)>0)return
            prior=count_multipatches(document%multipatches)
            do i=1,prior
                if(.not.mask%assemblies(i))cycle
                associate(def=>document%multipatches%groups(i)%definition)
                    mask%selected_patches(def%members,def%kind)=.false.
                end associate
            end do
            n=count(mask%patches)
            groups=count(mask%assemblies)
            objects=groups+count(mask%selected_patches)
            counts=count(mask%patches,dim=1)
            base=[(document%patches%patch_count(i),i=1,3)]
            error='The requested pattern exceeds the available geometry storage.'
            if(int(max(n,objects),int64)*pattern%copies>huge(1)-1)return
            if(any(base+int(counts,int64)*pattern%copies>huge(1)-1).or.prior+int(groups,int64)*pattern%copies>huge(1)-1)return
            allocate(draft%patches(n*pattern%copies),stat=stat)
            if(stat/=0)return
            allocate(batch%patch_ids(3,n*pattern%copies),stat=stat)
            if(stat/=0)return
            allocate(batch%resolutions(3,n*pattern%copies),stat=stat)
            if(stat/=0)return
            allocate(batch%added(objects*pattern%copies),stat=stat)
            if(stat/=0)return
            allocate(batch%groups%groups(groups*pattern%copies),stat=stat)
            if(stat/=0)return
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
            allocate(character(width+32)::batch%names(size(draft%patches)),stat=stat)
            if(stat/=0)return
            label=trim(pattern_names(pattern%mode))
            batch%source_count=objects
            group=0
            object=0
            next_id=base
            draft%stamp=document_undo_stamp(document)
            do copy=1,pattern%copies
                suffix=' · '//label//' '//integer_text(copy)
                do k=1,n
                    rank=sources(1,k)
                    id=sources(2,k)
                    slot=(copy-1)*n+k
                    next_id(rank)=next_id(rank)+1
                    batch%patch_ids(:,slot)=[rank,id,next_id(rank)]
                    batch%names(slot)=document%patches%patch_name(rank,id)//suffix
                    call copy_single_patch_geometry(rank,id,draft%patches(slot)%geometry,catalog=document%patches)
                    if(.not.allocated(draft%patches(slot)%geometry))then
                        error='The source geometry is unavailable.'
                        return
                    end if
                    call apply_pattern_placement(draft%patches(slot)%geometry,pattern,copy,error)
                    if(len(error)>0)return
                    batch%resolutions(:,slot)=studio_patch_resolution(rank,id,catalog=document%patches)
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
                            error=entry%validation%message
                            return
                        end if
                    end associate
                    object=object+1
                    batch%added(object)=selection_target_t(selection_assembly,prior+group)
                end do
            end do
        end associate
        error=''
    end subroutine

    subroutine publish_pattern_draft(document,draft,added,error)
        type(studio_document_t),intent(inout) :: document
        type(construction_draft),intent(inout) :: draft
        type(selection_target_t),allocatable,intent(out) :: added(:)
        character(:),allocatable,intent(out) :: error
        integer :: prior,i,j,rank,last,created,opacity,rgb(3)
        character(:),allocatable :: label
        error='The pattern preview changed. Preview the intended placement again.'
        if(.not.allocated(draft%pattern).or.document_undo_stamp(document)/=draft%stamp)return
        associate(batch=>draft%pattern)
            prior=count_multipatches(document%multipatches)
            label=trim(pattern_names(batch%request%mode))
            call publish_native_patches(draft%patches,batch%names,created,last,error,resolutions=batch%resolutions, &
                operation=label,catalog=document%patches)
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
                call get_studio_material(document%scene,rank,batch%patch_ids(2,i),rgb,opacity)
                call set_studio_material(document%scene,rank,batch%patch_ids(3,i),rgb,opacity)
            end do
            call move_alloc(batch%added,added)
        end associate
        deallocate(draft%pattern)
    end subroutine
end module studio_patterns
