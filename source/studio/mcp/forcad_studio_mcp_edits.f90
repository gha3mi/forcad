module forcad_studio_mcp_edits
    use fordebug, only: debug
    use, intrinsic :: iso_fortran_env, only: int64
    use qt, only: QJsonArray, QJsonObject, QJsonValue_Array, QJsonValue_Object, QJsonValue_String
    use forcad_studio_state, only: studio_t, dp
    use forcad_studio_scene, only: project_patch_exists
    use forcad_studio_patch, only: patch_inspection
    use forcad_studio_geometry_fit, only: publish_bezier,publish_fit
    use forcad_studio_multipatch, only: multipatch_draft
    use forcad_studio_multipatch_refine, only: commit_multipatch_refinement,edit_document_knots,move_document_knots,edit_document_degree
    use forcad_studio_mcp_mesh, only: mesh_plan,prepare_mesh,mesh_change_summary
    use forcad_studio_mcp_refinement, only: read_mcp_refinement,patch_target,read_parameter_edit,read_degree_edit
    use forcad_studio_patch_groups, only: count_multipatches, save_multipatch
    use forcad_studio_mcp_controls, only: edit_mcp_controls
    use forcad_studio_edit_history, only: document_undo_stamp
    use forcad_studio_geometry_ops, only: commit_patch_range, commit_patch_section,commit_patch_reverse,commit_patch_edge
    use forcad_studio_ui, only: generate_workspace_mesh, rename_project_patch, on_assistant_model_created, on_assistant_geometry_changed, &
        apply_patch_range, rebuild_project_tree, delete_project_patch, delete_project_assembly, &
        delete_project_mesh, delete_project_selection
    use forcad_studio_selection, only: selection_target_t,selection_patch,selection_assembly,selection_mesh
    use forcad_studio_mcp_arguments, only: only_fields, bounded_integer, number_arg, vector_arg, number_rows, integer_array_arg
    use forcad_studio_mcp_inspection, only: describe_diagnostic, describe_selection, patch_identity, assembly_identity, mesh_identity, active_rank, patch_kind
    use forcad_studio_labels, only: integer_text
    use forcad_studio_mcp_design, only: change_dimension,linked_sketch
    implicit none(type, external)
    private

    public :: edit_patch, copy_patch, rename_patch, delete_existing, assemble_patches, mesh_selection

contains

    subroutine edit_range(s,kind,id,axis,first,last,splitting,result,error)
        type(studio_t),intent(inout),target :: s
        integer,intent(in) :: kind,id,axis
        real(dp),intent(in) :: first,last
        logical,intent(in) :: splitting
        type(QJsonObject),intent(inout) :: result
        character(:),allocatable,intent(out) :: error
        type(debug) :: issue
        integer,allocatable :: split_members(:,:)
        type(QJsonArray) :: pairs
        type(QJsonObject) :: item
        integer :: created,previous,i

        if(active_rank(s)==kind.and.s%live_scene%variant==id)then
            call apply_patch_range(s,axis,first,last,splitting,created,error,split_members,issue)
        else
            previous=s%document%patches%active_id(kind)
            call commit_patch_range(s%document,kind,id,axis,first,last,splitting,created,error,split_members,issue)
            if(len(error)==0)then
                if(previous>0)call s%document%patches%set_active(kind,previous)
                call rebuild_project_tree(s)
                call on_assistant_geometry_changed(s,kind,id)
            end if
        end if
        if(.not.issue%ok)call describe_diagnostic(result,issue,error)
        if(len(error)>0)return
        if(allocated(split_members))then
            pairs=QJsonArray()
            do i=1,size(split_members,2)
                item=QJsonObject()
                call item%insert('lower',split_members(1,i))
                call item%insert('upper',split_members(2,i))
                call pairs%append(item)
                call item%delete()
            end do
            call result%insert('split_members',pairs)
            call pairs%delete()
        end if
        item=patch_identity(s,kind,created)
        call result%insert('created',item)
        call item%delete()
        call result%insert('changed',.true.)
        call describe_selection(s,result)
    end subroutine edit_range

    subroutine fit_samples(s,args,kind,id,rational,created,error,issue,result)
        use forcad_studio_mcp_arguments, only: unit_name
        type(studio_t),intent(inout) :: s
        type(QJsonObject),intent(in) :: args
        integer,intent(in) :: kind,id
        logical,intent(in) :: rational
        integer,intent(out) :: created
        real(dp) :: residual
        character(:),allocatable,intent(out) :: error
        type(debug),intent(out) :: issue
        type(QJsonObject),intent(inout) :: result
        type(patch_inspection) :: patch
        integer,allocatable :: counts(:),iterations
        real(dp),allocatable :: parameters(:,:),points(:,:),tolerance,regularization,damping,weight_regularization
        integer :: n,i

        error='Use one sample count per active direction and matching parameter and point rows in U-fastest order.'
        if(.not.integer_array_arg(args,'counts',counts,kind,kind,huge(1)))return
        n=1
        do i=1,kind
            if(n>huge(n)/counts(i))return
            n=n*counts(i)
        end do
        call s%document%patches%inspect(kind,id,patch,0,0,0,0)
        if(.not.patch%valid)return
        if(.not.number_rows(args,'parameters',parameters,kind,n))return
        if(.not.number_rows(args,'points',points,patch%coordinate_count,n))return
        if(args%contains('max_iterations'))iterations=bounded_integer(args,'max_iterations',1,huge(1))
        if(args%contains('tolerance'))tolerance=args%doubleValue('tolerance')
        if(args%contains('regularization'))regularization=args%doubleValue('regularization')
        if(args%contains('damping'))damping=args%doubleValue('damping')
        if(args%contains('weight_regularization'))weight_regularization=args%doubleValue('weight_regularization')
        call publish_fit(s%document,kind,id,rational,parameters,points,counts,created,residual,error,issue, &
            iterations,tolerance,regularization,damping,weight_regularization)
        if(len(error)>0.or..not.issue%ok)return
        call result%insert('sample_count',n)
        call result%insert('unit',unit_name(s%document%model_unit))
        call result%insert('max_residual',residual)
        call result%insert('converged',.true.)
    end subroutine fit_samples

    subroutine edit_patch(s,args,result,error)
        type(studio_t),intent(inout),target :: s
        type(QJsonObject),intent(in) :: args
        type(QJsonObject),intent(inout) :: result
        character(:),allocatable,intent(out) :: error
        type(patch_inspection) :: patch
        real(dp),allocatable :: knots(:)
        type(QJsonObject) :: item
        type(debug) :: issue
        character(:),allocatable :: op,direction
        integer :: kind,id,axis,repeats,applied,divisions,steps,created,face,edge,result_kind,first_id,element
        real(dp) :: tolerance,error_bound,first,last
        real(dp),allocatable :: removal_tolerance
        logical :: changed,assembly

        op=args%stringValue('op')
        if(op=='sketch')then
            call linked_sketch(s,args,result,error)
            return
        end if
        if(op=='dimension')then
            call change_dimension(s,args,result,error)
            return
        end if
        if(op=='control')then
            call edit_mcp_controls(s,args,result,error,kind,id,changed)
            if(len(error)>0)return
            if(changed)call on_assistant_geometry_changed(s,kind,id)
            call describe_selection(s,result)
            return
        end if
        call patch_target(s,args,op,kind,id,assembly,direction,axis,error)
        if(len(error)>0)return
        if(op=='sketch_edge')then
            error='Choose a linked sketch curve.'
            if(assembly)return
            if(kind/=1)return
            call linked_sketch(s,args,result,error,id)
            return
        end if
        if(assembly)then
            call edit_assembly(s,args,result,error,id,op)
            return
        end if
        error='Supply the fields required by this patch edit.'
        changed=.false.
        select case(op)
        case('move_knot','set_knot_values','insert_knot','remove_knot','set_interval','split','extract')
            call read_parameter_edit(s,args,op,kind,id,axis,knots,first,last,repeats,error,removal_tolerance)
            if(len(error)>0)return
            select case(op)
            case('move_knot','set_knot_values')
                call move_document_knots(s%document,kind,id,axis,knots,changed,error,issue)
            case('insert_knot','remove_knot')
                call edit_document_knots(s%document,kind,id,axis,first,repeats,op=='remove_knot',applied,error,issue, &
                    removal_tolerance,error_bound)
                if(len(error)==0)then
                    call result%insert('applied',applied)
                    if(op=='remove_knot')call result%insert('error_bound',error_bound)
                end if
                changed=applied>0
            case('set_interval')
                call s%document%patches%commit_interval(kind,axis,first,last,changed,error,id,issue)
            case default
                call edit_range(s,kind,id,axis,first,last,op=='split',result,error)
                return
            end select
            if(.not.issue%ok)call describe_diagnostic(result,issue,error)
        case('elevate_degree','reduce_degree','refine')
            call read_degree_edit(args,op,axis,steps,divisions,tolerance,error)
            if(len(error)>0)return
            call edit_document_degree(s%document,kind,id,axis,op,steps,divisions,tolerance,applied,error_bound,changed,error,issue)
            if(.not.issue%ok)call describe_diagnostic(result,issue,error)
            if(len(error)==0)then
                call result%insert('applied',applied)
                call result%insert('error_bound',error_bound)
                if(op=='refine')call result%insert('divisions',divisions)
            end if
        case('bezier','fit_bspline','fit_nurbs')
            if(op=='bezier')then
                element=bounded_integer(args,'element',1,huge(1),0)
                call publish_bezier(s%document,kind,id,element,first_id,created,error,issue)
            else
                call fit_samples(s,args,kind,id,op=='fit_nurbs',created,error,issue,result)
                if(len(error)==0)first_id=created
            end if
            if(.not.issue%ok)call describe_diagnostic(result,issue,error)
            if(len(error)>0)return
            call on_assistant_model_created(s,0,kind,created,0)
            item=patch_identity(s,kind,id)
            call result%insert('source',item)
            call item%delete()
            item=patch_identity(s,kind,first_id)
            call result%insert('created',item)
            call item%delete()
            call result%insert('created_count',created-first_id+1)
            call result%insert('changed',.true.)
            call describe_selection(s,result)
            return
        case('extract_section','extract_face','extract_edge')
            error='Choose a surface or volume to extract a section.'
            if(kind<2)return
            result_kind=kind-1
            if(op=='extract_edge')then
                error='Choose a surface or volume edge.'
                if(.not.only_fields(args,'|op|target|edge|'))return
                edge=bounded_integer(args,'edge',1,12)
                if(edge<1)return
                call commit_patch_edge(s%document,kind,id,edge,created,error,issue)
                result_kind=1
            else if(op=='extract_face')then
                error='Choose a volume face numbered 1–6 in U min, U max, V min, V max, W min, W max order.'
                if(kind/=3.or..not.only_fields(args,'|op|target|face|'))return
                face=bounded_integer(args,'face',1,6)
                if(face<1)return
                call s%document%patches%inspect(kind,id,patch,0,0,0,0)
                if(.not.patch%valid)return
                axis=(face+1)/2
                first=patch%bounds(2-mod(face,2),axis)
            else
                error='Supply an active U, V, or W direction and a literal parameter value.'
                if(.not.only_fields(args,'|op|target|axis|value|').or.axis<1.or.axis>kind)return
                if(.not.number_arg(args,'value',first))return
            end if
            if(op/='extract_edge')call commit_patch_section(s%document,kind,id,axis,first,created,error,issue)
            if(.not.issue%ok)call describe_diagnostic(result,issue,error)
            if(len(error)>0)return
            call on_assistant_model_created(s,0,result_kind,created,0)
            item=patch_identity(s,result_kind,created)
            call result%insert('created',item)
            call item%delete()
            call result%insert('changed',.true.)
            call describe_selection(s,result)
            return
        case('reverse')
            if(.not.only_fields(args,'|op|target|axis|'))return
            if(axis<1.or.axis>kind)return
            call commit_patch_reverse(s%document,kind,id,axis,changed,error)
        case default
            error='Unknown patch edit.'
        end select
        if(len(error)>0)return
        if(changed)call on_assistant_geometry_changed(s,kind,id)
        item=patch_identity(s,kind,id)
        call result%insert('target',item)
        call item%delete()
        call result%insert('changed',changed)
        call describe_selection(s,result)
    end subroutine edit_patch

    subroutine edit_assembly(s,args,result,error,id,op)
        type(studio_t),intent(inout),target :: s
        type(QJsonObject),intent(in) :: args
        type(QJsonObject),intent(inout) :: result
        character(:),allocatable,intent(out) :: error
        integer,intent(in) :: id
        character(*),intent(in) :: op
        type(QJsonObject) :: item
        type(debug) :: issue
        integer :: kind,member,axis,steps
        real(dp) :: knot
        logical :: changed

        error='Select an available multipatch.'
        if(id<1.or.id>count_multipatches(s%document%multipatches))return
        kind=s%document%multipatches%groups(id)%definition%kind
        call read_mcp_refinement(args,op,member,axis,steps,knot,error)
        if(len(error)>0)return
        if(op=='insert_knot')then
            call commit_multipatch_refinement(s%document,id,member,axis,steps,error,changed,knot=knot,diagnostic=issue)
        else
            call commit_multipatch_refinement(s%document,id,member,axis,steps,error,changed,diagnostic=issue)
        end if
        if(.not.issue%ok)call describe_diagnostic(result,issue,error)
        if(len(error)>0)return

        if(changed)call on_assistant_geometry_changed(s,kind,member)
        item=assembly_identity(s,id)
        call result%insert('target',item)
        call item%delete()
        call result%insert('changed',changed)
        call describe_selection(s,result)
    end subroutine edit_assembly

    subroutine copy_patch(s,args,result,error)
        type(studio_t),intent(inout),target :: s
        type(QJsonObject),intent(in) :: args
        type(QJsonObject),intent(inout) :: result
        character(:),allocatable,intent(out) :: error
        character(:),allocatable :: kind_name,name
        real(dp) :: offset(3)
        integer :: kind,id,created
        type(QJsonObject) :: item

        error='Copy a patch by kind and ID, with a name and an optional XYZ offset in model units.'
        if(.not.only_fields(args,'|kind|id|name|offset|').or.args%valueType('name')/=QJsonValue_String)return
        kind_name=args%stringValue('kind')
        kind=patch_kind(kind_name)
        id=bounded_integer(args,'id',1,huge(1))
        name=trim(adjustl(args%stringValue('name')))
        if(kind<1.or.id<1.or.len(name)==0)return
        if(.not.project_patch_exists(s%document%show_templates,kind,id,patches=s%document%patches))return
        offset=0.0_dp
        if(args%contains('offset'))then
            if(.not.vector_arg(args,'offset',offset))return
        end if
        call s%document%patches%add(kind,id,name,created,error,offset)
        if(len(error)>0)return
        if(created<1)then
            error='ForCAD Studio could not copy the patch.'
            return
        end if
        call on_assistant_model_created(s,0,kind,created,0,source_patch=id)
        item=patch_identity(s,kind,created)
        call result%insert('created',item)
        call item%delete()
        call result%insert('created_kind',kind_name)
        call result%insert('created_id',created)
        call describe_selection(s,result)
    end subroutine copy_patch

    subroutine rename_patch(s,args,result,error)
        type(studio_t),intent(inout) :: s
        type(QJsonObject),intent(in) :: args
        type(QJsonObject),intent(inout) :: result
        character(:),allocatable,intent(out) :: error
        type(QJsonObject) :: item
        character(:),allocatable :: name
        integer :: kind,id
        logical :: changed

        error='Rename a patch with its kind and ID and a name of 1 to 96 characters.'
        if(.not.only_fields(args,'|kind|id|name|'))return
        kind=patch_kind(args%stringValue('kind'))
        id=bounded_integer(args,'id',1,huge(1))
        name=trim(adjustl(args%stringValue('name')))
        if(kind<1.or.id<1.or.len(name)==0.or.len(name)>96)return
        call rename_project_patch(s,kind,id,name,error,changed)
        if(len(error)>0)return
        item=patch_identity(s,kind,id)
        call result%insert('target',item)
        call item%delete()
        call result%insert('changed',changed)
        call result%insert('undo_available',document_undo_stamp(s%document)>0_int64)
    end subroutine rename_patch

    subroutine delete_existing(s,args,result,error)
        type(studio_t),intent(inout),target :: s
        type(QJsonObject),intent(in) :: args
        type(QJsonObject),intent(inout) :: result
        character(:),allocatable,intent(out) :: error
        type(selection_target_t), allocatable :: targets(:)
        type(QJsonArray) :: entries
        type(QJsonObject) :: entry
        integer :: i,removed
        logical :: valid

        if(args%contains('targets'))then
            error='Supply an array of exact object kinds and IDs from inspect.'
            if(.not.only_fields(args,'|targets|').or.args%valueType('targets')/=QJsonValue_Array)return
            entries=args%arrayValue('targets')
            allocate(targets(entries%size()))
            do i=1,size(targets)
                valid=entries%typeAt(i-1)==QJsonValue_Object
                if(valid)then
                    entry=entries%objectAt(i-1)
                    valid=read_delete_target(entry,targets(i))
                    call entry%delete()
                end if
                if(valid)cycle
                call entries%delete()
                return
            end do
            call entries%delete()
            call delete_project_selection(s,targets,removed,error)
        else if(args%contains('selection'))then
            error='Set selection to true to delete the selected whole objects.'
            if(.not.only_fields(args,'|selection|').or..not.args%boolValue('selection'))return
            if(s%selection%count()==0)return
            targets=s%selection%items()
            call delete_project_selection(s,targets,removed,error)
        else
            call delete_one_object(s,args,error)
            removed=1
        end if
        if(len(error)>0)return
        call result%insert('deleted',.true.)
        call result%insert('deleted_count',removed)
        call describe_selection(s,result)
    end subroutine delete_existing

    logical function read_delete_target(args,target) result(valid)
        type(QJsonObject), intent(in) :: args
        type(selection_target_t), intent(out) :: target
        character(:), allocatable :: name
        integer :: id,rank

        valid=.false.
        if(.not.only_fields(args,'|kind|id|'))return
        id=bounded_integer(args,'id',1,huge(1))
        if(id<1)return
        name=args%stringValue('kind')
        select case(name)
        case('assembly')
            target=selection_target_t(selection_assembly,id)
        case('mesh')
            target=selection_target_t(selection_mesh,id)
        case default
            rank=patch_kind(name)
            if(rank==0)return
            target=selection_target_t(selection_patch,id,rank)
        end select
        valid=.true.
    end function read_delete_target

    subroutine delete_one_object(s,args,error)
        type(studio_t),intent(inout),target :: s
        type(QJsonObject),intent(in) :: args
        character(:), allocatable, intent(out) :: error
        type(selection_target_t) :: target

        error='Delete requires an object kind and a positive ID from inspect.'
        if(.not.read_delete_target(args,target))return
        select case(target%category)
        case(selection_assembly)
            call delete_project_assembly(s,target%id,error)
        case(selection_mesh)
            call delete_project_mesh(s,target%id,error)
        case(selection_patch)
            call delete_project_patch(s,target%rank,target%id,error)
        case default
            return
        end select
    end subroutine delete_one_object

    subroutine assemble_patches(s,args,result,error)
        use forcad_studio_mcp_interfaces, only: read_assembly
        type(studio_t),intent(inout),target :: s
        type(QJsonObject),intent(in) :: args
        type(QJsonObject),intent(inout) :: result
        character(:),allocatable,intent(out) :: error
        type(multipatch_draft) :: draft
        type(QJsonObject) :: summary
        integer :: id
        type(debug) :: issue

        call read_assembly(s,args,id,draft,error,issue)
        if(len(error)==0)call save_multipatch(s%document%multipatches,id,draft,error,catalog=s%document%patches, &
            meshes=s%document%meshes,diagnostic=issue)
        if(.not.issue%ok)call describe_diagnostic(result,issue,error)
        if(len(error)>0)return
        if(allocated(s%interfaces))deallocate(s%interfaces)
        call on_assistant_model_created(s,id,draft%kind,0,0)
        summary=assembly_identity(s,id)
        call result%insert('assembly',summary)
        call summary%delete()
    end subroutine assemble_patches

    subroutine mesh_selection(s,args,result,error)
        type(studio_t), intent(inout), target :: s
        type(QJsonObject), intent(in) :: args
        type(QJsonObject), intent(inout) :: result
        character(:), allocatable, intent(out) :: error
        type(mesh_plan) :: plan
        character(:),allocatable :: summary
        type(QJsonObject) :: item
        integer :: id
        call prepare_mesh(s,args,plan,error,.false.)
        if(plan%diagnostic%has_error())call describe_diagnostic(result,plan%diagnostic,error)
        if(len(error)>0)return
        error=plan%blocked
        if(len(error)>0)return
        summary=mesh_change_summary(s,plan,.true.)
        call move_alloc(plan%requested,plan%sizing%cells)
        call generate_workspace_mesh(s,source_override=plan%source,prepared_sizing=plan%sizing,mesh_id=id,failure=error,issue=plan%diagnostic)
        if(plan%diagnostic%has_error())call describe_diagnostic(result,plan%diagnostic)
        if(len(error)>0)return
        item=mesh_identity(s,id)
        call result%insert('mesh',item)
        call result%insert('summary',summary)
        call item%delete()
    end subroutine

end module forcad_studio_mcp_edits
