! Scene links, native validation snapshots, and Undo for multipatch definitions.
module forcad_studio_patch_groups
    use fordebug, only: debug, debug_error
    use forcad_core, only: rk, multipatch_volume_t => multipatch_volume, connection_t => connection, volume_t => volume
    use, intrinsic :: iso_fortran_env, only: int64
    use forcad_studio_multipatch, only: multipatch_draft, multipatch_join, multipatch_result, inspect_multipatch
    use forcad_studio_patch, only: next_patch_revision, studio_native_patch, studio_patch_catalog, studio_patch_replay
    use forcad_studio_labels, only: integer_text
    use forcad_studio_core_mesh, only: joined_cells_match
    use forcad_studio_core_transforms, only: native_patch_kind
    use forcad_studio_core_assembly, only: stored_join_matches
    use forcad_studio_mesh, only: studio_mesh_t, build_planned_volume_mesh
    use forcad_studio_history_storage, only: empty_history_blob,history_blob,release_history_blob
    use forcad_studio_multipatch_stream, only: save_group_history,load_group_history
    implicit none(type, external)
    private
    integer, parameter :: created=1, revised=2, removed=3

    type :: multipatch_entry
        type(multipatch_draft) :: definition
        type(multipatch_result) :: validation
        class(*), allocatable :: native
        integer(int64), allocatable :: revisions(:)
    end type multipatch_entry

    type :: multipatch_edit
        integer :: action=0,index=0
        integer(int64) :: stamp=0_int64, batch_stamp=0_int64
        type(history_blob) :: previous=empty_history_blob
    end type multipatch_edit

    type, public :: multipatch_replay
        type(multipatch_edit), private :: edit
        type(history_blob), private :: displaced=empty_history_blob
        type(studio_patch_replay), private :: patches
    end type multipatch_replay

    type, public :: multipatch_collection
        type(multipatch_entry), allocatable :: groups(:)
        type(multipatch_edit), allocatable, private :: history(:)
    contains
        procedure :: revision => group_revision
    end type multipatch_collection

    public :: append_staged_groups, stage_studio_join
    public :: extend_assembly_face,publish_assembly_extension,attach_multipatch_revision,split_assembly_member
    public :: count_multipatches, save_multipatch, remove_multipatch, refresh_multipatch, refresh_mesh_links
    public :: multipatch_undo_stamp, undo_multipatch, multipatch_contains
    public :: publish_multipatch_volume
    interface publish_multipatch_volume
        module procedure publish_constructed_assembly
    end interface
    public :: restore_multipatch_definitions, publish_constructed_assembly, move_multipatch_collection
    public :: redo_multipatch,release_multipatch_replay,clear_multipatch_history,multipatch_construction_stamp
    public :: append_multipatch_definitions,truncate_multipatches
    public :: erase_multipatch_definitions,insert_multipatch_definitions
    public :: commit_multipatch_patch_edits, validate_multipatch_patch_edits
contains
    subroutine commit_multipatch_patch_edits(collection,id,kind,targets,candidates,operation,catalog,changed,error,preserve_mesh,diagnostic)
        type(debug), optional, intent(out) :: diagnostic
        type(multipatch_collection), intent(inout) :: collection
        integer, intent(in) :: id,kind,targets(:)
        type(studio_native_patch), intent(inout) :: candidates(:)
        character(*), intent(in) :: operation
        type(studio_patch_catalog), intent(inout) :: catalog
        logical, intent(out) :: changed
        character(:), allocatable, intent(out) :: error
        logical, intent(in), optional :: preserve_mesh
        type(multipatch_entry), allocatable :: staged(:)
        integer :: group,i

        changed=.false.
        call validate_multipatch_patch_edits(collection,id,kind,targets,candidates,catalog,error,staged,diagnostic)
        if(len(error)>0)return
        call catalog%commit_edits(kind,targets,candidates,id,changed,error,operation,preserve_mesh)
        if(.not.changed)return
        do group=1,count_multipatches(collection)
            associate(definition=>collection%groups(group)%definition)
                if(definition%kind/=kind)cycle
                if(.not.any([(any(definition%members==targets(i)),i=1,size(targets))]))cycle
            end associate
            call update_entry(collection%groups(group),.false.,catalog,staged(group))
        end do
    end subroutine commit_multipatch_patch_edits

    subroutine validate_multipatch_patch_edits(collection,id,kind,targets,candidates,catalog,error,staged,diagnostic)
        type(debug), optional, intent(out) :: diagnostic
        type(multipatch_collection), intent(in) :: collection
        integer, intent(in) :: id,kind,targets(:)
        type(studio_native_patch), intent(in) :: candidates(:)
        type(studio_patch_catalog), intent(in) :: catalog
        character(:), allocatable, intent(out) :: error
        type(multipatch_entry), allocatable, optional, intent(out) :: staged(:)
        type(multipatch_result) :: checked
        class(*), allocatable :: native
        integer :: group,join
        logical, allocatable :: recheck(:)
        integer(int64), allocatable :: revisions(:)
        integer :: i

        if(present(staged))allocate(staged(count_multipatches(collection)))
        do group=1,count_multipatches(collection)
            associate(definition=>collection%groups(group)%definition)
                if(definition%kind/=kind)cycle
                if(group/=id)then
                    if(.not.allocated(definition%joins))cycle
                    if(.not.any([(touches_join(definition%joins(join),targets),join=1,size(definition%joins))]))cycle
                end if
                revisions=[(catalog%patch_revision(kind,definition%members(i)),i=1,size(definition%members))]
                call affected_joins(collection%groups(group),revisions,recheck,targets)
                call inspect_multipatch(definition,checked,native,candidates,catalog,targets,recheck, &
                    collection%groups(group)%validation%rational)
                if(.not.checked%valid)then
                    if(present(diagnostic))diagnostic=checked%diagnostic
                    error='The edit would violate a join in '//definition%name//'.'
                    do join=1,size(checked%joins)
                        if(checked%joins(join)%valid)cycle
                        error=error//' Join '//integer_text(join)//' · '//checked%joins(join)%message
                        exit
                    end do
                    return
                end if
                ! Reuse only within this synchronous commit. A later edit must validate its own candidates.
                if(present(staged))then
                    staged(group)%validation=checked
                    call move_alloc(native,staged(group)%native)
                end if
            end associate
        end do

        error=''
    end subroutine validate_multipatch_patch_edits

    ! An absent mask requests a complete validation. Never reuse a previous failure.
    subroutine affected_joins(entry,revisions,recheck,targets)
        type(multipatch_entry), intent(in) :: entry
        integer(int64), intent(in) :: revisions(:)
        logical, allocatable, intent(out) :: recheck(:)
        integer, optional, intent(in) :: targets(:)
        logical, allocatable :: changed(:)
        integer :: i,a,b

        if(.not.entry%validation%valid.or..not.allocated(entry%native))return
        if(.not.allocated(entry%revisions).or..not.allocated(entry%validation%members))return
        if(size(revisions)/=size(entry%revisions).or.any(revisions<0_int64))return
        associate(definition=>entry%definition)
            if(definition%kind/=entry%validation%kind.or.size(revisions)==0)return
            if(allocated(definition%joins))then
                if(size(definition%joins)/=entry%validation%connections)return
            else if(entry%validation%connections/=0)then
                return
            end if
            if(size(definition%members)/=size(entry%validation%members))return
            if(any(definition%members/=entry%validation%members))return
            changed=revisions/=entry%revisions
            if(present(targets))then
                do i=1,size(changed)
                    if(any(targets==definition%members(i)))changed(i)=.true.
                end do
            end if
            ! All combined equations share the first member's physical origin.
            if(changed(1))return
            allocate(recheck(entry%validation%connections))
            do i=1,size(recheck)
                associate(join=>definition%joins(i))
                    if(.not.stored_join_matches(entry%native,i,join,definition%members,a,b))then
                        deallocate(recheck)
                        return
                    end if
                    recheck(i)=changed(a).or.changed(b)
                end associate
            end do
        end associate
    end subroutine

    logical function touches_join(join,targets) result(touches)
        type(multipatch_join), intent(in) :: join
        integer, intent(in) :: targets(:)

        touches=join%continuity>=0.and.any(targets==join%patch_a.or.targets==join%patch_b)
    end function touches_join

    subroutine move_multipatch_collection(source,destination)
        type(multipatch_collection), intent(inout) :: source
        type(multipatch_collection), intent(out) :: destination

        call move_alloc(source%groups,destination%groups)
        call move_alloc(source%history,destination%history)
    end subroutine move_multipatch_collection

    subroutine restore_multipatch_definitions(collection,definitions,catalog,meshes)
        type(studio_mesh_t), intent(inout), optional :: meshes(:)
        type(multipatch_collection), intent(out) :: collection
        type(multipatch_draft), intent(in) :: definitions(:)
        type(studio_patch_catalog), intent(in) :: catalog
        integer :: i

        allocate(collection%groups(size(definitions)))
        do i=1,size(definitions)
            collection%groups(i)%definition=definitions(i)
            call update_entry(collection%groups(i),.true.,catalog)
            call refresh_mesh_links(collection%groups(i)%definition,meshes)
        end do
    end subroutine restore_multipatch_definitions

    integer function count_multipatches(collection) result(n)
        type(multipatch_collection), intent(in) :: collection
        n=0
        if(allocated(collection%groups))n=size(collection%groups)
    end function count_multipatches

    logical function multipatch_contains(collection,id,kind,variant) result(included)
        type(multipatch_collection), intent(in) :: collection
        integer, intent(in) :: id,kind,variant
        included=.false.
        if(id<1.or.id>count_multipatches(collection))return
        associate(definition=>collection%groups(id)%definition)
            included=definition%kind==kind.and.any(definition%members==variant)
        end associate
    end function multipatch_contains

    subroutine update_entry(entry,force,catalog,staged)
        type(multipatch_entry), intent(inout) :: entry
        type(multipatch_entry), intent(inout), optional :: staged
        logical, intent(in) :: force
        type(studio_patch_catalog), intent(in) :: catalog
        integer(int64), allocatable :: revisions(:)
        integer :: i
        logical, allocatable :: recheck(:)
        logical :: rational

        associate(definition=>entry%definition)
            revisions=[(catalog%patch_revision(definition%kind,definition%members(i)),i=1,size(definition%members))]
            if(present(staged))then
                if(allocated(staged%native))then
                    call move_alloc(revisions,entry%revisions)
                    entry%validation=staged%validation
                    call move_alloc(staged%native,entry%native)
                    return
                end if
            end if
            if(.not.force)call affected_joins(entry,revisions,recheck)
            if(allocated(recheck))then
                if(all(entry%revisions==revisions))return
            end if
            rational=entry%validation%rational
            call move_alloc(revisions,entry%revisions)
            call inspect_multipatch(definition,entry%validation,entry%native,catalog=catalog,recheck=recheck,previous_rational=rational)
        end associate
    end subroutine update_entry

    subroutine refresh_multipatch(collection,id,force,catalog)
        type(multipatch_collection), intent(inout) :: collection
        integer, intent(in) :: id
        logical, intent(in) :: force
        type(studio_patch_catalog), intent(in) :: catalog
        if(id<1.or.id>count_multipatches(collection))return
        call update_entry(collection%groups(id),force,catalog)
    end subroutine refresh_multipatch

    subroutine remember(collection,edit)
        type(multipatch_collection), intent(inout) :: collection
        type(multipatch_edit), intent(in) :: edit

        if(.not.allocated(collection%history))allocate(collection%history(0))
        collection%history=[collection%history,edit]
    end subroutine remember

    subroutine save_multipatch(collection,id,definition,error,catalog,meshes,diagnostic)
        type(debug), optional, intent(out) :: diagnostic
        type(multipatch_collection), intent(inout) :: collection
        type(studio_mesh_t), intent(inout), optional :: meshes(:)
        integer, intent(inout) :: id
        type(multipatch_draft), intent(in) :: definition
        character(:), allocatable, intent(out) :: error
        type(studio_patch_catalog), intent(inout) :: catalog
        type(multipatch_entry) :: entry
        type(multipatch_edit) :: edit
        integer :: n,i

        n=count_multipatches(collection)
        error='Select a valid multipatch.'
        if(id<0.or.id>n)return
        if(.not.allocated(definition%name).or..not.allocated(definition%members))return
        error='Enter a name for the multipatch.'
        if(len_trim(definition%name)==0)return
        do i=1,n
            if(i==id)cycle
            if(collection%groups(i)%definition%name/=trim(definition%name))cycle
            error='A multipatch already uses this name.'
            return
        end do
        entry%definition=definition
        entry%definition%name=trim(definition%name)
        call update_entry(entry,.true.,catalog)
        if(.not.entry%validation%valid)then
            error=entry%validation%message
            if(present(diagnostic))diagnostic=entry%validation%diagnostic
            return
        end if
        call store_entry(collection,id,entry,edit,error,catalog,meshes)
    end subroutine save_multipatch

    subroutine publish_constructed_assembly(collection,name,patches,names,joins,id,error,mesh_samples,mesh,catalog,diagnostic)
        type(debug), optional, intent(out) :: diagnostic
        type(multipatch_collection), intent(inout) :: collection
        character(*), intent(in) :: name,names(:)
        type(studio_native_patch), intent(in) :: patches(:)
        type(multipatch_join), intent(in) :: joins(:)
        integer, intent(out) :: id
        character(:), allocatable, intent(out) :: error
        type(studio_patch_catalog), intent(inout) :: catalog
        type(multipatch_entry) :: entry
        type(multipatch_edit) :: edit
        integer :: first,last,kind,i
        integer :: resolution(3,size(patches))
        integer, optional, intent(in) :: mesh_samples(3)
        type(studio_mesh_t), optional, intent(out) :: mesh

        id=0
        error='Enter a name for the multipatch.'
        if(len_trim(name)==0)return
        do i=1,count_multipatches(collection)
            if(collection%groups(i)%definition%name/=trim(name))cycle
            error='A multipatch already uses the name '//trim(name)//'. Ask for a different name.'
            return
        end do

        ! Validate the complete native group before publishing any catalog rows.
        if(size(patches)<2.or.size(names)/=size(patches))then
            error='An assembly requires at least two named patches.'
            return
        end if
        if(any([(.not.allocated(patches(i)%geometry),i=1,size(patches))]))then
            error='A construction patch is unavailable.'
            return
        end if
        kind=native_patch_kind(patches(1)%geometry)
        if(any([(native_patch_kind(patches(i)%geometry)/=kind,i=2,size(patches))]))then
            error='Assembly members must have the same dimension.'
            return
        end if
        if(present(mesh_samples).and.kind/=3)then
            error='A stitched hex mesh requires volume patches.'
            return
        end if
        entry%definition%kind=kind
        entry%definition%name=trim(name)
        entry%definition%members=[(i,i=1,size(patches))]
        entry%definition%joins=joins
        call inspect_multipatch(entry%definition,entry%validation,entry%native,patches)
        if(.not.entry%validation%valid)then
            error=entry%validation%message
            if(present(diagnostic))diagnostic=entry%validation%diagnostic
            return
        end if

        ! Sample the approved mesh before either object enters the project.
        resolution=4
        if(present(mesh_samples).and.present(mesh))then
            call build_planned_volume_mesh(mesh_samples,joins,entry%native,mesh,error,diagnostic)
            if(len(error)>0)return
            resolution=7
        end if
        call catalog%publish(patches,names,kind,last,error,resolutions=resolution, &
            operation='multipatch construction')
        if(len(error)>0)return
        first=last-size(patches)+1
        entry%definition%members=entry%definition%members+first-1
        entry%validation%members=entry%definition%members
        entry%definition%joins%patch_a=entry%definition%joins%patch_a+first-1
        entry%definition%joins%patch_b=entry%definition%joins%patch_b+first-1
        entry%revisions=[(catalog%patch_revision(kind,i),i=first,last)]
        edit%batch_stamp=catalog%undo_stamp()
        call store_entry(collection,id,entry,edit,error,catalog)
        if(len(error)>0)return
        if(present(mesh_samples).and.present(mesh))then
            mesh%group=id
            mesh%name=trim(name)//' · Hex mesh'
            mesh%source_group=trim(name)
            mesh%parts%variant=collection%groups(id)%definition%members
            mesh%parts%revision=[(catalog%patch_revision(kind,i,mesh=.true.),i=first,last)]
            mesh%construction_stamp=multipatch_undo_stamp(collection,catalog)
        end if
    end subroutine publish_constructed_assembly

    ! Core connections use one-based local indices. Studio persists document patch IDs.
    subroutine stage_studio_join(c,members,join,error)
        type(connection_t), intent(in) :: c
        integer, intent(in) :: members(:)
        type(multipatch_join), intent(out) :: join
        character(:), allocatable, intent(out) :: error
        integer :: a,b

        a=c%patch_id_a()
        b=c%patch_id_b()
        error='Choose two different members of the multipatch.'
        if(min(a,b)<1.or.max(a,b)>size(members).or.a==b)return
        error='Studio cannot store multivariate or projective transition jets.'
        if(c%has_transition_jet().or.c%has_projective_jet())return
        join%patch_a=members(a)
        join%patch_b=members(b)
        join%side_a=c%side_id_a()
        join%side_b=c%side_id_b()
        join%continuity=c%continuity()
        join%reverse=c%is_reversed()
        join%swap=c%is_swapped()
        join%flip=c%is_flipped([1,2])
        join%geometric=c%is_geometric()
        if(join%geometric)join%reparameterization=c%reparameterization()
        error=''
    end subroutine stage_studio_join

    subroutine split_assembly_member(collection,group,source,axis,value,created,error,catalog,meshes,children,diagnostic,cut_axes)
        use forcad_core, only: multipatch_curve_t => multipatch_curve, multipatch_surface_t => multipatch_surface, &
            curve_t => curve, surface_t => surface
        type(debug), optional, intent(out) :: diagnostic
        type(multipatch_collection),intent(inout) :: collection
        integer,intent(in) :: group,source,axis
        real(rk),intent(in) :: value
        integer,intent(out) :: created
        character(:),allocatable,intent(out) :: error
        type(studio_patch_catalog),intent(inout) :: catalog
        type(studio_mesh_t),intent(inout),optional :: meshes(:)
        integer,allocatable,intent(out) :: children(:,:)
        integer,allocatable,optional,intent(out) :: cut_axes(:)
        class(*),allocatable :: native
        type(multipatch_draft) :: definition
        type(connection_t) :: c
        type(history_blob) :: previous
        type(studio_native_patch),allocatable :: pieces(:)
        integer,allocatable :: upper(:),dirs(:),ids(:),resolution(:,:)
        character(:),allocatable :: names(:),label
        integer :: member,n,added,njoin,i,j,part,id,other,maxlen,kind,last
        type(curve_t) :: curve
        type(surface_t) :: surface
        type(volume_t) :: volume

        created=0
        error='Choose a member of a valid assembly.'
        if(group<1.or.group>count_multipatches(collection))return
        call refresh_multipatch(collection,group,.false.,catalog)
        associate(entry=>collection%groups(group))
            if(.not.entry%validation%valid.or..not.allocated(entry%native))return
            definition=entry%definition
            member=findloc(definition%members,source,dim=1)
            if(member==0)return
            error='ForCAD could not split the assembly. Check the parameter, propagated cut, wrapping and interface continuity.'
            select type(original=>entry%native)
            type is(multipatch_curve_t)
                allocate(multipatch_curve_t::native)
                select type(native)
                type is(multipatch_curve_t)
                    call original%split_member_copy(member,axis,value,native,upper,dirs)
                    if(.not.native%err%ok)then
                        error=trim(native%err%get_message())
                        if(present(diagnostic))diagnostic=native%err
                        return
                    end if
                    njoin=native%connection_count()
                end select
            type is(multipatch_surface_t)
                allocate(multipatch_surface_t::native)
                select type(native)
                type is(multipatch_surface_t)
                    call original%split_member_copy(member,axis,value,native,upper,dirs)
                    if(.not.native%err%ok)then
                        error=trim(native%err%get_message())
                        if(present(diagnostic))diagnostic=native%err
                        return
                    end if
                    njoin=native%connection_count()
                end select
            type is(multipatch_volume_t)
                allocate(multipatch_volume_t::native)
                select type(native)
                type is(multipatch_volume_t)
                    call original%split_member_copy(member,axis,value,native,upper,dirs)
                    if(.not.native%err%ok)then
                        error=trim(native%err%get_message())
                        if(present(diagnostic))diagnostic=native%err
                        return
                    end if
                    njoin=native%connection_count()
                end select
            class default
                return
            end select
        end associate
        n=size(upper)
        added=count(upper>0)
        kind=definition%kind
        allocate(ids(2*added),resolution(3,2*added),pieces(2*added),children(2,added))
        if(present(cut_axes))allocate(cut_axes(added))
        maxlen=1
        do i=1,n
            if(upper(i)==0)cycle
            id=definition%members(i)
            do other=1,count_multipatches(collection)
                if(other==group)cycle
                if(multipatch_contains(collection,other,kind,id))then
                    error='A patch affected by this split belongs to another assembly. Resolve the shared membership first.'
                    return
                end if
            end do
            label=catalog%patch_name(kind,id)
            maxlen=max(maxlen,len(label)+len(' · Upper'))
        end do
        allocate(character(maxlen)::names(2*added))
        do i=1,n
            if(upper(i)==0)cycle
            j=upper(i)-n
            id=definition%members(i)
            children(:,j)=[id,catalog%patch_count(kind)+j]
            if(present(cut_axes))cut_axes(j)=dirs(i)
            ids(j)=id
            ids(added+j)=0
            names(j)=catalog%patch_name(kind,id)
            names(added+j)=trim(names(j))//' · Upper'
            resolution(:,j)=catalog%patch_resolution(kind,id)
            resolution(:,added+j)=resolution(:,j)
            do part=0,1
                id=merge(i,upper(i),part==0)
                select type(native)
                type is(multipatch_curve_t)
                    curve=native%patch(id)
                    allocate(pieces(j+added*part)%geometry,source=curve)
                type is(multipatch_surface_t)
                    surface=native%patch(id)
                    allocate(pieces(j+added*part)%geometry,source=surface)
                type is(multipatch_volume_t)
                    volume=native%patch(id)
                    allocate(pieces(j+added*part)%geometry,source=volume)
                end select
            end do
        end do
        definition%members=[definition%members,children(2,:)]
        if(allocated(definition%joins))deallocate(definition%joins)
        allocate(definition%joins(njoin))
        do i=1,njoin
            select type(native)
            type is(multipatch_curve_t)
                c=native%connection(i)
            type is(multipatch_surface_t)
                c=native%connection(i)
            type is(multipatch_volume_t)
                c=native%connection(i)
            end select
            call stage_studio_join(c,definition%members,definition%joins(i),error)
            if(len(error)>0)return
        end do
        deallocate(native)
        error='Could not save the assembly topology for Undo.'
        if(.not.save_group_history([collection%groups(group)%definition],previous,catalog%history_path()))return
        call catalog%publish(pieces,names,kind,last,error,resolutions=resolution,operation='split assembly',replace_ids=ids)
        if(len(error)>0)then
            call release_history_blob(previous)
            return
        end if
        call attach_multipatch_revision(collection,group,definition,catalog%undo_stamp(),previous,catalog,meshes)
        created=children(2,upper(member)-n)
    end subroutine split_assembly_member

    subroutine extend_assembly_face(collection,group,source,side,vector,name,created,diagnostic,catalog,meshes,preview,preview_join)
        type(multipatch_collection),intent(inout) :: collection
        integer,intent(in) :: group,source,side
        real(rk),intent(in) :: vector(3)
        character(*),intent(in) :: name
        integer,intent(out) :: created
        type(debug),intent(out) :: diagnostic
        type(studio_patch_catalog),intent(inout) :: catalog
        type(studio_mesh_t),intent(inout),optional :: meshes(:)
        type(studio_native_patch),intent(out),optional :: preview
        type(multipatch_join),intent(out),optional :: preview_join
        type(volume_t) :: addition
        type(connection_t) :: connection
        type(multipatch_join) :: join
        type(studio_native_patch) :: patches(1)
        integer :: member

        created=0
        if(len_trim(name)==0)then
            call diagnostic%set(code=2001,category='workspace',location='extend_face', &
                message='The new volume needs a name.',suggestion='Enter a name for the extension.',severity=debug_error)
            return
        end if
        member=0
        if(group>=1.and.group<=count_multipatches(collection))then
            associate(definition=>collection%groups(group)%definition)
                if(definition%kind==3)member=findloc(definition%members,source,dim=1)
            end associate
        end if
        if(member==0)then
            call missing_extension_source(diagnostic)
            return
        end if
        call refresh_multipatch(collection,group,.false.,catalog)
        associate(entry=>collection%groups(group))
            if(.not.entry%validation%valid.or..not.allocated(entry%native))then
                call diagnostic%set(code=2003,category='workspace',location='extend_face', &
                    message='The assembly is unavailable for editing.', &
                    suggestion='Check the assembly members and interfaces.',severity=debug_error)
                return
            end if
            select type(native=>entry%native)
            type is(multipatch_volume_t)
                call native%prepare_face_extension(member,side,vector,addition,connection,diagnostic)
            class default
                call missing_extension_source(diagnostic)
            end select
        end associate
        if(diagnostic%has_error())return
        allocate(patches(1)%geometry,source=addition)
        join%patch_a=source
        join%side_a=connection%side_id_a()
        join%side_b=connection%side_id_b()
        join%continuity=connection%continuity()
        join%reverse=connection%is_reversed()
        join%swap=connection%is_swapped()
        join%flip=connection%is_flipped([1,2])
        if(present(preview))then
            call move_alloc(patches(1)%geometry,preview%geometry)
            if(present(preview_join))preview_join=join
            return
        end if
        call publish_assembly_extension(collection,group,patches,[trim(name)],join,created,diagnostic,catalog,meshes)
    end subroutine extend_assembly_face

    subroutine missing_extension_source(diagnostic)
        type(debug),intent(out) :: diagnostic
        call diagnostic%set(code=2002,category='workspace',location='extend_face', &
            message='The source face is unavailable in the target assembly.', &
            suggestion='Select a volume face in the target assembly.',severity=debug_error)
    end subroutine

    subroutine publish_assembly_extension(collection,group,patches,names,new_join,created,diagnostic,catalog,meshes)
        type(multipatch_collection),intent(inout) :: collection
        integer,intent(in) :: group
        type(studio_native_patch),intent(in) :: patches(:)
        character(*),intent(in) :: names(:)
        type(multipatch_join),intent(in) :: new_join
        integer,intent(out) :: created
        type(debug),intent(out) :: diagnostic
        type(studio_patch_catalog),intent(inout) :: catalog
        type(studio_mesh_t),optional,intent(inout) :: meshes(:)
        type(multipatch_draft) :: definition
        type(multipatch_join) :: join
        type(history_blob) :: previous
        character(:),allocatable :: error
        integer :: kind,id
        created=0
        if(.not.multipatch_contains(collection,group,3,new_join%patch_a))then
            call missing_extension_source(diagnostic)
            return
        end if
        if(size(patches)/=1.or.size(names)/=1)then
            call diagnostic%set(code=2004,category='workspace',location='extend_face', &
                message='An extension requires one new volume and one name.', &
                suggestion='Recreate the extension from the source face.',severity=debug_error)
            return
        end if
        definition=collection%groups(group)%definition
        join=new_join
        if(.not.save_group_history([definition],previous,catalog%history_path()))then
            call diagnostic%set(code=2005,category='workspace',location='extend_face', &
                message='Could not save the assembly for Undo.', &
                suggestion='Check free space and write access in the project folder.',severity=debug_error)
            return
        end if
        call catalog%publish(patches,names,kind,id,error,operation='extend multipatch face')
        if(len(error)>0)then
            call release_history_blob(previous)
            if(len(error)>len(diagnostic%get_message()))error='The new volume could not be validated.'
            call diagnostic%set(code=2006,category='workspace',location='extend_face', &
                message=error, &
                suggestion='Check the source geometry and project storage.',severity=debug_error)
            return
        end if
        join%patch_b=id
        definition%members=[definition%members,id]
        if(.not.allocated(definition%joins))allocate(definition%joins(0))
        definition%joins=[definition%joins,join]
        call attach_multipatch_revision(collection,group,definition,catalog%undo_stamp(),previous,catalog,meshes)
        created=id
    end subroutine publish_assembly_extension

    subroutine attach_multipatch_revision(collection,id,definition,batch_stamp,previous,catalog,meshes)
        type(multipatch_collection),intent(inout) :: collection
        integer,intent(in) :: id
        type(multipatch_draft),intent(in) :: definition
        integer(int64),intent(in) :: batch_stamp
        type(history_blob),intent(in) :: previous
        type(studio_patch_catalog),intent(in) :: catalog
        type(studio_mesh_t),intent(inout),optional :: meshes(:)
        type(multipatch_entry) :: entry
        type(multipatch_edit) :: edit
        entry%definition=definition
        call update_entry(entry,.true.,catalog)
        edit%previous=previous
        edit%batch_stamp=batch_stamp
        edit%action=revised
        edit%index=id
        edit%stamp=next_patch_revision()
        call replace_group(entry,collection%groups(id),meshes)
        call remember(collection,edit)
    end subroutine attach_multipatch_revision

    subroutine store_entry(collection,id,entry,edit,error,catalog,meshes)
        type(multipatch_collection), intent(inout) :: collection
        type(studio_mesh_t), intent(inout), optional :: meshes(:)
        integer, intent(inout) :: id
        type(multipatch_entry), intent(inout) :: entry
        type(multipatch_edit), intent(inout) :: edit
        character(:), allocatable, intent(out) :: error
        type(studio_patch_catalog), intent(in) :: catalog

        error=''
        if(id==0)then
            id=count_multipatches(collection)+1
            edit%action=created
            call insert_group(collection,id,entry,meshes)
        else
            edit%action=revised
            if(.not.save_group_history([collection%groups(id)%definition],edit%previous,catalog%history_path()))then
                error='Could not record the multipatch changes on disk.'
                return
            end if
            call replace_group(entry,collection%groups(id),meshes)
        end if
        edit%index=id
        edit%stamp=next_patch_revision()
        call remember(collection,edit)
    end subroutine store_entry

    subroutine remove_multipatch(collection,id,catalog,error)
        type(multipatch_collection), intent(inout) :: collection
        integer, intent(in) :: id
        type(studio_patch_catalog), intent(inout) :: catalog
        character(:), allocatable, intent(out), optional :: error
        type(multipatch_edit) :: edit

        if(present(error))error='Select a valid multipatch.'
        if(id<1.or.id>count_multipatches(collection))return
        if(.not.save_group_history([collection%groups(id)%definition],edit%previous,catalog%history_path()))then
            if(present(error))error='Could not record the removed multipatch on disk.'
            return
        end if
        edit%action=removed
        edit%index=id
        edit%stamp=next_patch_revision()
        call remember(collection,edit)
        call remove_group(collection,id)
        if(present(error))error=''
    end subroutine remove_multipatch

    ! An analysis attached to one group must survive edits to another group.
    ! Insertions/deletions that renumber a slot change its identity too.
    integer(int64) function group_revision(self,id) result(stamp)
        class(multipatch_collection), intent(in) :: self
        integer, intent(in) :: id
        integer :: i

        stamp=-1
        if(id<1.or.id>count_multipatches(self))return
        associate(group=>self%groups(id))
            if(.not.group%validation%valid.or..not.allocated(group%native))return
            if(.not.allocated(group%revisions))return
            stamp=maxval(group%revisions)
        end associate
        if(.not.allocated(self%history))return
        do i=size(self%history),1,-1
            associate(edit=>self%history(i))
                if(edit%index/=id.and.(edit%action/=removed.or.edit%index>id))cycle
                stamp=max(stamp,edit%stamp)
                return
            end associate
        end do
    end function

    integer(int64) function multipatch_undo_stamp(collection,catalog) result(stamp)
        type(multipatch_collection), intent(in) :: collection
        type(studio_patch_catalog), intent(in) :: catalog

        stamp=0
        if(.not.allocated(collection%history))return
        if(size(collection%history)==0)return
        associate(edit=>collection%history(size(collection%history)))
            if(edit%batch_stamp>0)then
                if(catalog%usable_undo_stamp(edit%batch_stamp)==0)return
            end if
            stamp=catalog%usable_undo_stamp(edit%stamp)
        end associate
    end function multipatch_undo_stamp

    integer(int64) function multipatch_construction_stamp(collection,catalog) result(stamp)
        type(multipatch_collection), intent(in) :: collection
        type(studio_patch_catalog), intent(in) :: catalog

        stamp=0
        if(multipatch_undo_stamp(collection,catalog)==0)return
        associate(edit=>collection%history(size(collection%history)))
            if(edit%batch_stamp>0)stamp=edit%stamp
        end associate
    end function multipatch_construction_stamp

    subroutine undo_multipatch(collection,selection,message,creation_stamp,catalog,replay,meshes)
        type(multipatch_collection), intent(inout) :: collection
        type(studio_mesh_t), intent(inout), optional :: meshes(:)
        integer, intent(out) :: selection
        character(:), allocatable, intent(out) :: message
        integer(int64), optional, intent(out) :: creation_stamp
        type(studio_patch_catalog), intent(inout) :: catalog
        type(multipatch_replay), intent(out), optional :: replay
        type(multipatch_entry) :: restored
        type(multipatch_draft), allocatable :: definitions(:)
        type(multipatch_edit) :: edit
        type(history_blob) :: displaced
        integer :: at,id,kind
        character(:), allocatable :: error

        selection=0
        message=''
        if(present(creation_stamp))creation_stamp=0
        if(multipatch_undo_stamp(collection,catalog)==0)return
        at=size(collection%history)
        edit=collection%history(at)
        id=edit%index
        if(edit%action/=created)then
            if(.not.load_group_history(edit%previous,definitions))then
                message='Could not read the multipatch history.'
                return
            end if
            if(size(definitions)/=1)return
            restored%definition=definitions(1)
        end if
        if(present(replay).and.edit%action/=removed)then
            if(.not.save_group_history([collection%groups(id)%definition],displaced,catalog%history_path()))then
                message='Could not write the multipatch redo data.'
                return
            end if
        end if

        if(edit%batch_stamp>0)then
            if(catalog%undo_stamp()/=edit%batch_stamp)then
                message='Undo the later geometry edit first.'
                call release_history_blob(displaced)
                return
            end if
            if(present(replay))then
                call catalog%undo(kind,error,replay=replay%patches)
            else
                call catalog%undo(kind,error)
            end if
            if(len(error)>0.or.kind==0)then
                message=error
                call release_history_blob(displaced)
                return
            end if
        end if
        if(edit%action/=created)call update_entry(restored,.true.,catalog)
        select case(edit%action)
        case(created)
            message='Multipatch creation undone'
            if(edit%batch_stamp>0)then
                message='Multipatch construction undone'
                if(present(creation_stamp))creation_stamp=edit%stamp
            end if
            call remove_group(collection,id)
        case(revised)
            call replace_group(restored,collection%groups(id),meshes)
            message='Multipatch changes undone'
            selection=id
        case(removed)
            call insert_group(collection,id,restored,meshes)
            message='Multipatch restored'
            selection=id
        case default
            message='The multipatch Undo entry has an unknown action.'
            call release_history_blob(displaced)
            return
        end select
        collection%history=collection%history(:at-1)
        if(present(replay))then
            replay%edit=edit
            replay%displaced=displaced
        else
            call release_history_blob(edit%previous)
        end if
    end subroutine undo_multipatch

    subroutine redo_multipatch(collection,replay,changed,message,catalog,meshes)
        type(multipatch_collection), intent(inout) :: collection
        type(studio_mesh_t), intent(inout), optional :: meshes(:)
        type(multipatch_replay), intent(inout) :: replay
        logical, intent(out) :: changed
        character(:), allocatable, intent(out) :: message
        type(studio_patch_catalog), intent(inout) :: catalog
        type(multipatch_draft), allocatable :: definitions(:)
        type(multipatch_entry) :: restored
        integer :: id

        changed=.false.
        message='Could not read the multipatch redo data.'
        id=replay%edit%index
        if(replay%edit%action/=removed)then
            if(.not.load_group_history(replay%displaced,definitions))return
            if(size(definitions)/=1)return
            restored%definition=definitions(1)
        end if
        if(replay%edit%batch_stamp>0)then
            call catalog%redo(replay%patches,message)
            if(len(message)>0)return
        end if
        select case(replay%edit%action)
        case(created)
            call update_entry(restored,.true.,catalog)
            call insert_group(collection,id,restored,meshes)
        case(revised)
            call update_entry(restored,.true.,catalog)
            call replace_group(restored,collection%groups(id),meshes)
        case(removed)
            call remove_group(collection,id)
        case default
            message='The multipatch Redo entry has an unknown action.'
            return
        end select
        call remember(collection,replay%edit)
        replay%edit=multipatch_edit()
        call release_history_blob(replay%displaced)
        changed=.true.
        message=''
    end subroutine redo_multipatch

    subroutine release_multipatch_replay(replay)
        type(multipatch_replay), intent(inout) :: replay

        call release_history_blob(replay%edit%previous)
        call release_history_blob(replay%displaced)
        call replay%patches%release()
    end subroutine release_multipatch_replay

    subroutine clear_multipatch_history(collection)
        type(multipatch_collection), intent(inout) :: collection
        integer :: i

        if(.not.allocated(collection%history))return
        do i=1,size(collection%history)
            call release_history_blob(collection%history(i)%previous)
        end do
        deallocate(collection%history)
    end subroutine clear_multipatch_history

    subroutine replace_group(replacement,current,meshes)
        type(multipatch_entry), intent(inout) :: replacement,current
        type(studio_mesh_t), intent(inout), optional :: meshes(:)

        call refresh_mesh_links(replacement%definition,meshes,current%definition%name)
        call move_group(replacement,current)
    end subroutine replace_group

    subroutine refresh_mesh_links(definition,meshes,previous_name)
        type(multipatch_draft), intent(in) :: definition
        type(studio_mesh_t), intent(inout), optional :: meshes(:)
        character(*), intent(in), optional :: previous_name
        integer :: i

        if(.not.present(meshes))return
        do i=1,size(meshes)
            associate(mesh=>meshes(i))
                if(.not.allocated(mesh%source_group))cycle
                if(present(previous_name))then
                    if(mesh%source_group==previous_name)mesh%source_group=definition%name
                end if
                if(mesh%source_group/=definition%name.or..not.allocated(mesh%connected_cells))cycle
                mesh%joins_current=.false.
                if(.not.allocated(definition%joins).or..not.allocated(mesh%parts))cycle
                if(size(definition%joins)==0.or.definition%kind/=mesh%kind)cycle
                if(size(definition%members)/=size(mesh%parts))cycle
                if(any(definition%members/=mesh%parts%variant))cycle
                mesh%joins_current=joined_cells_match(mesh%parts,definition%joins,mesh%connected_cells)
            end associate
        end do
    end subroutine refresh_mesh_links

    subroutine move_group(source,destination)
        type(multipatch_entry), intent(inout) :: source
        type(multipatch_entry), intent(out) :: destination

        destination%definition%kind=source%definition%kind
        call move_alloc(source%definition%name,destination%definition%name)
        call move_alloc(source%definition%members,destination%definition%members)
        call move_alloc(source%definition%joins,destination%definition%joins)
        destination%validation=source%validation
        call move_alloc(source%native,destination%native)
        call move_alloc(source%revisions,destination%revisions)
    end subroutine move_group

    subroutine append_staged_groups(collection,staged)
        type(multipatch_collection),intent(inout) :: collection,staged
        type(multipatch_entry),allocatable :: resized(:)
        integer :: i,n
        n=count_multipatches(collection)
        if(n==0)then
            call move_alloc(staged%groups,collection%groups)
            return
        end if
        allocate(resized(n+size(staged%groups)))
        do i=1,n
            call move_group(collection%groups(i),resized(i))
        end do
        do i=1,size(staged%groups)
            call move_group(staged%groups(i),resized(n+i))
        end do
        call move_alloc(resized,collection%groups)
    end subroutine

    subroutine insert_group(collection,id,entry,meshes)
        type(studio_mesh_t), intent(inout), optional :: meshes(:)
        type(multipatch_collection), intent(inout) :: collection
        integer, intent(in) :: id
        type(multipatch_entry), intent(inout) :: entry
        type(multipatch_entry), allocatable :: resized(:)
        integer :: n,i

        n=count_multipatches(collection)
        allocate(resized(n+1))
        do i=1,id-1
            call move_group(collection%groups(i),resized(i))
        end do
        call refresh_mesh_links(entry%definition,meshes)
        call move_group(entry,resized(id))
        do i=id,n
            call move_group(collection%groups(i),resized(i+1))
        end do
        call move_alloc(resized,collection%groups)
    end subroutine insert_group

    subroutine remove_group(collection,id)
        type(multipatch_collection), intent(inout) :: collection
        integer, intent(in) :: id
        type(multipatch_entry), allocatable :: resized(:)
        integer :: n,i

        n=count_multipatches(collection)
        allocate(resized(n-1))
        do i=1,id-1
            call move_group(collection%groups(i),resized(i))
        end do
        do i=id+1,n
            call move_group(collection%groups(i),resized(i-1))
        end do
        call move_alloc(resized,collection%groups)
    end subroutine remove_group

    subroutine truncate_multipatches(collection,n)
        type(multipatch_collection), intent(inout) :: collection
        integer, intent(in) :: n
        type(multipatch_entry), allocatable :: retained(:)
        integer :: i

        if(n==count_multipatches(collection))return
        allocate(retained(n))
        do i=1,n
            call move_group(collection%groups(i),retained(i))
        end do
        call move_alloc(retained,collection%groups)
    end subroutine truncate_multipatches

    subroutine append_multipatch_definitions(collection,definitions,catalog,meshes)
        type(studio_mesh_t), intent(inout), optional :: meshes(:)
        type(multipatch_collection), intent(inout) :: collection
        type(multipatch_draft), intent(in) :: definitions(:)
        type(studio_patch_catalog), intent(in) :: catalog
        type(multipatch_entry), allocatable :: groups(:)
        integer :: i,n

        if(size(definitions)==0)return
        n=count_multipatches(collection)
        allocate(groups(n+size(definitions)))
        do i=1,n
            call move_group(collection%groups(i),groups(i))
        end do
        do i=1,size(definitions)
            groups(n+i)%definition=definitions(i)
            call update_entry(groups(n+i),.true.,catalog)
            call refresh_mesh_links(groups(n+i)%definition,meshes)
        end do
        call move_alloc(groups,collection%groups)
    end subroutine append_multipatch_definitions

    subroutine erase_multipatch_definitions(collection,positions)
        type(multipatch_collection), intent(inout) :: collection
        integer, intent(in) :: positions(:)
        type(multipatch_entry), allocatable :: retained(:)
        logical, allocatable :: deleted(:)
        integer :: size_before,source,target

        if(size(positions)==0)return
        size_before=count_multipatches(collection)
        allocate(deleted(size_before),source=.false.)
        deleted(positions)=.true.
        allocate(retained(size_before-size(positions)))
        target=0
        do source=1,size_before
            if(deleted(source))cycle
            target=target+1
            call move_group(collection%groups(source),retained(target))
        end do
        call move_alloc(retained,collection%groups)
    end subroutine erase_multipatch_definitions

    subroutine insert_multipatch_definitions(collection,positions,definitions,catalog,meshes)
        type(studio_mesh_t), intent(inout), optional :: meshes(:)
        type(multipatch_collection), intent(inout) :: collection
        integer, intent(in) :: positions(:)
        type(multipatch_draft), intent(in) :: definitions(:)
        type(studio_patch_catalog), intent(in) :: catalog
        type(multipatch_entry), allocatable :: restored(:)
        logical, allocatable :: inserted(:)
        integer :: size_after,source,target,i

        if(size(positions)==0)return
        size_after=count_multipatches(collection)+size(positions)
        allocate(restored(size_after),inserted(size_after))
        inserted=.false.
        inserted(positions)=.true.
        do i=1,size(positions)
            target=positions(i)
            restored(target)%definition=definitions(i)
            call update_entry(restored(target),.true.,catalog)
            call refresh_mesh_links(restored(target)%definition,meshes)
        end do
        source=0
        do target=1,size_after
            if(inserted(target))cycle
            source=source+1
            call move_group(collection%groups(source),restored(target))
        end do
        call move_alloc(restored,collection%groups)
    end subroutine insert_multipatch_definitions
end module forcad_studio_patch_groups
