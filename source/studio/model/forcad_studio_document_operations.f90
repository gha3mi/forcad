submodule (forcad_studio_document) forcad_studio_document_operations
    use forcad_studio_selection, only: move_unique_targets
    use forcad_studio_core_create, only: extrude_operation, revolve_operation, sweep_operation, loft_operation
    use forcad_studio_construction, only: publish_selected_construction
    use forcad_studio_scene, only: refresh_studio_scene
    use forcad_studio_mesh_ops, only: read_document_mesh_source, generate_document_mesh, mesh_source_t, mesh_publication_t
    use forcad_studio_mesh_updates, only: mesh_update_batch, prepare_mesh_updates, run_mesh_updates, publish_mesh_updates
    use forcad_studio_parametric, only: manage_parameter, edit_dimension, describe_dimension
    use forcad_studio_document_exchange, only: iges_import, read_iges_import, publish_iges_import, export_document_geometry
    use forcad_studio_exchange, only: export_studio_mesh, studio_exchange_suffix
    use forcad_studio_project_merge, only: merge_studio_document
    use forcad_studio_project_file, only: open_project_document
    use forcad_studio_measurements, only: measure_document_geometry
    use forcad_studio_patterns, only: pattern_geometry
    use forcad_studio_deform_edit, only: deformation_edit, begin_deformation_edit
    implicit none(type, external)
contains

    module procedure document_add_model
        use forcad_studio_dimensions, only: studio_design_t, store_model_branch, replay_design_change
        type(studio_document_t), pointer :: native
        type(studio_native_patch), allocatable :: objects(:)
        type(selection_target_t), allocatable :: targets(:)
        type(history_blob) :: blob
        type(dimension_edit) :: edit
        type(feature_t) :: info
        integer, allocatable :: roots(:), variants(:)
        logical, allocatable :: selected(:)
        character(:), allocatable :: error
        integer :: i,kind,id,keep,counts(3)

        native => self%storage()
        if(.not.design%err%ok)then
            self%err=design%err
            return
        end if
        associate(catalog=>native%patches)
            allocate(targets(size(names)),roots(size(names)),variants(size(names)))
            allocate(selected(design%feature_count()),source=.false.)
            counts=[(catalog%patch_count(i),i=1,3)]
            do i=1,size(names)
                id=design%id(names(i))
                if(id<1)exit
                if(selected(id))exit
                call design%feature(id,info)
                kind=info%rank()
                if(kind<1.or.kind>3.or.info%is_detached().or.info%has_pattern())exit
                selected(id)=.true.
                counts(kind)=counts(kind)+1
                roots(i)=id
                variants(i)=counts(kind)
                call targets(i)%patch(kind,variants(i))
            end do
            if(size(names)==0.or.i<=size(names))then
                call self%report('add','Choose distinct, linked curve, surface or volume definitions.')
                return
            end if
            keep=0
            if(allocated(catalog%design))keep=catalog%design%model%feature_count()
            call store_model_branch(design,native%model_unit,roots,variants,keep,catalog%history_path(),blob,error)
            if(len(error)==0)then
                if(.not.allocated(catalog%design))allocate(studio_design_t::catalog%design)
                call replay_design_change(catalog%design,blob,.true.,edit,error)
            end if
            if(len(error)==0)then
                allocate(objects(size(names)))
                do i=1,size(names)
                    id=catalog%design%model%id(names(i))
                    call read_design_geometry(catalog%design,id,targets(i)%rank,objects(i),error)
                    if(len(error)>0)exit
                end do
                if(len(error)==0)call catalog%publish(objects,names,kind,id,error,operation='construction')
                if(len(error)>0)call catalog%design%model%discard_appended(keep)
            end if
            if(len(error)==0)then
                call catalog%bind_dimensions(edit,blob)
                call move_unique_targets(targets,added)
                call refresh_studio_scene(native%scene,catalog)
            else
                call release_history_blob(blob)
            end if
        end associate
        call self%report('add',error)
    end procedure document_add_model

    module procedure duplicate_pattern
        type(selection_target_t), allocatable :: created(:)
        type(debug) :: issue
        character(:), allocatable :: error
        type(studio_document_t), pointer :: native

        native => self%storage()
        error='Choose at least one patch or multipatch.'
        if(items%count()>0)then
            call pattern_geometry(native,items%items(),rule,created,error,issue,parameter=parameter)
            if(len(error)==0)call move_unique_targets(created,added)
        end if
        call self%report('pattern',error,issue)
    end procedure duplicate_pattern

    module procedure fit_edit_lattice
        integer :: kind,group
        integer, allocatable :: ids(:)
        type(deformation_edit) :: edit
        type(debug) :: issue
        character(:), allocatable :: error
        type(studio_document_t), pointer :: native

        native => self%storage()
        call self%members(item,kind,ids,group)
        call begin_deformation_edit(native,kind,ids,group,edit,error,diagnostic=issue)
        if(len(error)==0)lattice=edit%lattice
        call self%report('fit_lattice',error,issue)
    end procedure fit_edit_lattice

    module procedure measure_geometry
        integer :: kind,group
        integer, allocatable :: ids(:)
        character(:), allocatable :: error
        type(studio_document_t), pointer :: native

        native => self%storage()
        call self%members(item,kind,ids,group)
        call measure_document_geometry(native,kind,ids,value,error,reversed)
        call self%report('measure',error)
    end procedure measure_geometry

    module procedure import_file
        type(iges_import) :: job
        type(studio_document_t) :: source
        type(debug) :: issue
        character(:), allocatable :: error
        integer :: kind,id,added,skipped
        type(studio_document_t), pointer :: native

        native => self%storage()
        select case(studio_exchange_suffix(path))
        case('.fcad')
            call open_project_document(source,path,error)
            if(len(error)==0)then
                if(merge_studio_document(native,source,error))error=''
            end if
            call source%clear_history()
        case('.igs','.iges')
            job%path=path
            if(allocated(native%project_directory))job%directory=native%project_directory
            job%model_unit=native%model_unit
            if(present(source_unit))job%source_unit=source_unit
            call read_iges_import(job)
            call publish_iges_import(native,job,kind,id,added,skipped,error,diagnostic=issue)
        case default
            error='Choose a ForCAD or IGES file.'
        end select
        if(len(error)==0)call refresh_studio_scene(native%scene,native%patches)
        call self%report('import',error,issue)
    end procedure import_file

    module procedure export_file
        type(debug) :: issue
        character(:), allocatable :: error
        type(studio_document_t), pointer :: native

        native => self%storage()
        if (.not. item%is_whole() .or. .not. self%exists(item)) then
            call self%report('export', 'Choose an existing patch, multipatch or mesh.')
            return
        end if
        select case(item%category)
        case(selection_mesh)
            if (.not. native%mesh_valid(item%id)) then
                call self%report('export', 'Regenerate the stale mesh before exporting.')
                return
            end if
            call export_studio_mesh(native%meshes(item%id),path,error,issue)
        case(selection_patch,selection_assembly)
            call export_document_geometry(native,item%rank,item%id,merge(item%id,0,item%category==selection_assembly), &
                path,error,issue)
        case default
            call self%report('export', 'Choose a patch, multipatch or mesh.')
            return
        end select
        call self%report('export',error,issue)
    end procedure export_file

    module procedure finish_construction
        type(studio_document_t), pointer :: native

        native => self%storage()
        if(len(error)==0)then
            call refresh_studio_scene(native%scene,native%patches)
            call item%patch(kind,native%patches%active_id(kind))
        end if
        call self%report(operation,error,issue)
    end procedure finish_construction

    module procedure extrude_profile
        integer :: kind
        character(:), allocatable :: error
        type(debug) :: issue
        type(studio_document_t), pointer :: native

        native => self%storage()
        call publish_selected_construction(extrude_operation,[profile],name,kind,error,vector=vector, &
            catalog=native%patches,diagnostic=issue)
        call self%constructed(kind,item,'extrude',error,issue)
    end procedure extrude_profile

    module procedure revolve_profile
        integer :: kind
        character(:), allocatable :: error
        type(debug) :: issue
        type(studio_document_t), pointer :: native

        native => self%storage()
        call publish_selected_construction(revolve_operation,[profile],name,kind,error,axis,pivot,angle, &
            catalog=native%patches,diagnostic=issue)
        call self%constructed(kind,item,'revolve',error,issue)
    end procedure revolve_profile

    module procedure sweep_profile
        integer :: kind
        character(:), allocatable :: error
        type(debug) :: issue
        type(studio_document_t), pointer :: native

        native => self%storage()
        call publish_selected_construction(sweep_operation,[profile],name,kind,error,spine=path,catalog=native%patches, &
            attachment=attachment,follow_tolerance=tolerance,reference=reference,profile_frame=frame,diagnostic=issue)
        call self%constructed(kind,item,'sweep',error,issue)
    end procedure sweep_profile

    module procedure loft_profiles
        integer :: kind
        character(:), allocatable :: error
        type(debug) :: issue
        type(studio_document_t), pointer :: native

        native => self%storage()
        call publish_selected_construction(loft_operation,profiles,name,kind,error,degree=degree,catalog=native%patches, &
            match_sections=match_sections,orientations=orientations,parameters=parameters,diagnostic=issue)
        call self%constructed(kind,item,'loft',error,issue)
    end procedure loft_profiles

    module procedure generate_mesh
        use forcad_studio_mesh, only: mesh_rule_t, set_mesh_expression, resolve_mesh_rule
        use forcad_studio_mesh_ops, only: unique_mesh_source
        use forcad_studio_mesh_updates, only: saved_mesh_sizing
        type(mesh_source_t) :: source
        type(mesh_publication_t) :: result
        type(mesh_rule_t), allocatable :: rule
        type(debug) :: issue
        character(:), allocatable :: error
        type(studio_document_t), pointer :: native
        integer, allocatable :: counts(:,:),uniform(:)
        integer :: i,rank,values(3)
        real(rk), allocatable :: length
        real(rk) :: target
        logical :: saved

        native => self%storage()
        if (.not.item%is_whole().or..not.self%exists(item)) then
            call self%report('generate_mesh','Choose a patch, multipatch or existing mesh.')
            return
        end if
        saved=.false.
        if(present(reuse))saved=reuse
        if(count([present(cell_counts),present(patch_cells),present(target_size),present(cell_expressions), &
            present(target_expression),saved])/=1)then
            call self%report('generate_mesh','Supply exactly one sizing method or explicitly reuse the saved sizing.')
            return
        end if
        source=read_document_mesh_source(native,item%rank,item%id,merge(item%id,0,item%category==selection_assembly), &
            merge(item%id,0,item%category==selection_mesh))
        rank=source%kind
        if(rank<1.or.rank>3)then
            call self%report('generate_mesh','The source of the requested mesh is unavailable.')
            return
        end if
        if(saved)then
            if(.not.item%is_mesh().and..not.unique_mesh_source(native,source))then
                call self%report('generate_mesh','Reuse requires one existing mesh. Select a mesh explicitly.')
                return
            end if
            call saved_mesh_sizing(native,source,values,counts,target,rule,error,issue)
        else if(present(cell_expressions).or.present(target_expression))then
            allocate(rule)
            error='Supply one expression per direction or one target length, up to 256 characters each.'
            if(present(cell_expressions))then
                if(size(cell_expressions)==rank)then
                    do i=1,rank
                        if(.not.set_mesh_expression(rule,i,cell_expressions(i)))exit
                    end do
                    if(i>rank)error=''
                end if
            else
                if(set_mesh_expression(rule,1,target_expression))error=''
            end if
            if(len(error)==0)call resolve_mesh_rule(rule,native%patches%design,native%model_unit, &
                present(target_expression),values(:rank),target,error)
        else
            call generate_document_mesh(native,source,cell_counts,conforming,source%mesh_id,result,error, &
                patch_cells=patch_cells,target_size=target_size,synchronize=synchronize,diagnostic=issue)
            if(len(error)==0)call mesh%mesh(result%id)
            call self%report('generate_mesh',error,issue)
            return
        end if
        if(len(error)==0)then
            if(target>0)then
                length=target
            else if(.not.allocated(counts))then
                uniform=values(:rank)
            end if
            call generate_document_mesh(native,source,uniform,conforming,source%mesh_id,result,error, &
                patch_cells=counts,target_size=length,synchronize=synchronize,diagnostic=issue,rule=rule)
        end if
        if(len(error)==0)call mesh%mesh(result%id)
        call self%report('generate_mesh',error,issue)
    end procedure generate_mesh

    module procedure update_meshes
        type(mesh_update_batch) :: batch
        integer, allocatable :: updated(:)
        character(:), allocatable :: error
        type(debug) :: issue
        type(studio_document_t), pointer :: native

        native => self%storage()
        call prepare_mesh_updates(native,.false.,batch)
        call run_mesh_updates(batch)
        call publish_mesh_updates(native,batch,0,updated,error,issue)
        call self%report('update_meshes',error,issue)
    end procedure update_meshes

    module procedure add_parameter
        type(debug) :: issue
        character(:), allocatable :: error
        logical :: changed
        type(studio_document_t), pointer :: native

        native => self%storage()
        id=0
        call manage_parameter(native,'create',id,name,expression,quantity,native%display_unit,changed,error,diagnostic=issue)
        call self%report('add_parameter',error,issue)
    end procedure add_parameter

    module procedure set_expression
        type(debug) :: issue
        character(:), allocatable :: error
        logical :: changed
        type(studio_document_t), pointer :: native

        native => self%storage()
        call edit_dimension(native,id,expression,native%display_unit,changed,error,diagnostic=issue)
        call self%report('set_expression',error,issue)
    end procedure set_expression

    module procedure read_dimension
        type(studio_document_t), pointer :: native

        native => self%storage()
        call self%err%reset()
        call describe_dimension(native%patches,id,native%display_unit,name,expression,value,driving)
        if(len(name)==0)call self%report('dimension','Choose a dimension in the current design.')
    end procedure read_dimension

    module procedure read_dependencies
        type(studio_document_t), pointer :: native

        native => self%storage()
        if(.not.allocated(native%patches%design))then
            call self%report('dependencies','The document has no parametric design.')
            return
        end if
        associate(model=>native%patches%design%model)
            call model%dependencies(name,inputs,users)
            self%err=model%err
            call model%err%reset()
        end associate
    end procedure read_dependencies

    module procedure document_mesh_sizing
        type(studio_document_t), pointer :: native
        integer :: rank,n,i

        native => self%storage()
        call self%err%reset()
        if(.not.item%is_mesh().or.item%id<1.or.item%id>native%mesh_count())then
            call self%report('mesh_sizing','Choose an existing mesh.')
            return
        end if
        associate(mesh=>native%meshes(item%id))
            rank=mesh%kind
            n=size(mesh%parts)
            if(present(target_size))target_size=mesh%target_size
            if(present(current))current=native%mesh_valid(item%id)
            if(present(conforming))conforming=allocated(mesh%connected_cells)
            if(present(synchronize))synchronize=mesh%synchronize
            if(present(requested))allocate(requested(rank,n))
            if(present(resolved))allocate(resolved(rank,n))
            if(present(requested).or.present(resolved))then
                do i=1,n
                    if(present(resolved))resolved(:,i)=mesh%parts(i)%samples(:rank)-1
                    if(present(requested))requested(:,i)=mesh%parts(i)%samples(:rank)-1
                end do
                if(present(requested).and.allocated(mesh%requested))requested=mesh%requested
            end if
            if(present(expressions))then
                if(allocated(mesh%rule))then
                    expressions=mesh%rule%text(:merge(1,rank,mesh%target_size>0))
                else
                    allocate(character(1)::expressions(0))
                end if
            end if
        end associate
    end procedure document_mesh_sizing

    module procedure document_feature
        type(studio_document_t), pointer :: native
        integer :: handle

        native => self%storage()
        call self%err%reset()
        if(present(id))id=0
        if(present(name))name=''
        if(.not.item%is_patch().or..not.native%exists(item))then
            call self%report('feature','Choose a single project patch.')
            return
        end if
        handle=native%patches%linked_feature(item%rank,item%id)
        if(handle==0)return
        associate(d=>native%patches%design)
            call d%model%feature(handle,definition)
            if(present(id))id=d%persistent_id(handle)
            if(present(name))name=d%model%name(handle)
        end associate
    end procedure document_feature

    module procedure document_add_feature
        use forcad_studio_core_primitives, only: primitive_actions, primitive_placement, line_shape, rectangle_shape, cylinder_shape
        use forcad_studio_parametric, only: primitive_fields, create_design_patch
        use forcad_studio_dimensions, only: resolve_fields
        use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
        type(dimension_edit) :: edit
        character(10) :: labels(3),anchor
        integer :: op,n
        real(rk) :: values(3),start(3)
        type(studio_document_t), pointer :: native
        type(debug) :: issue
        character(:), allocatable :: error

        native => self%storage()
        call self%err%reset()
        op=findloc(primitive_actions,operation,dim=1)
        n=size(dimensions)
        start=0
        if(present(origin))start=origin
        call primitive_fields(op,n==3,labels,anchor,values)
        if(op<line_shape.or.n/=count(labels/='').or.len_trim(name)==0.or.index(name,achar(0))>0.or. &
            .not.all(ieee_is_finite(start)))then
            call self%report('add_feature','Choose a named supported primitive, finite origin and matching dimensions.')
            return
        end if
        edit%frame_index=native%frames%active
        if(present(frame))edit%frame_index=native%frames%index_of(frame)
        if(edit%frame_index<0)then
            call self%report('add_feature','Choose an existing working frame.')
            return
        end if
        edit%shape=op
        edit%kind=merge(1,3,op<rectangle_shape)
        if(op==rectangle_shape.or.op==cylinder_shape)edit%kind=2
        edit%variant=native%patches%patch_count(edit%kind)+1
        edit%base=native%frames%placement_at(edit%frame_index)
        call primitive_placement(op,start,edit%placement,error)
        if(op==line_shape)then
            if(n==3)then
                edit%origin=start
            else
                edit%placement%origin=start
            end if
        end if
        if(len(error)==0)call resolve_fields(native%patches%design,native%model_unit,edit%kind,edit%variant, &
            labels(:n),dimensions,native%model_unit,edit%fields,values(:n),error)
        if(len(error)==0)call create_design_patch(native%patches,edit,name,error,issue)
        call self%constructed(edit%kind,item,'add_feature',error,issue)
    end procedure document_add_feature

    module procedure document_sketch
        use forcad_studio_parametric, only: sketch_input,create_design_patch
        type(studio_document_t), pointer :: native
        type(dimension_edit) :: edit
        type(debug) :: issue
        character(:), allocatable :: error

        native => self%storage()
        call self%err%reset()
        error='Choose a sketch name.'
        if(len_trim(name)>0.and.index(name,achar(0))==0) then
          call sketch_input(native,points,constraints,edit,error,dimensions,closed,frame)
        end if
        if(len(error)==0)call create_design_patch(native%patches,edit,name,error,issue)
        call self%constructed(1,item,'sketch',error,issue)
    end procedure document_sketch

    module procedure document_sketch_edge
        use forcad_studio_parametric, only: sketch_edge_input,create_design_patch
        type(studio_document_t), pointer :: native
        type(dimension_edit) :: edit
        type(debug) :: issue
        character(:), allocatable :: error

        native => self%storage()
        call self%err%reset()
        error='Choose a current sketch and a name for the linked segment.'
        if(len_trim(name)>0.and.scan(name,achar(0))==0.and.source%rank==1.and.source%is_patch().and.native%exists(source)) then
          call sketch_edge_input(native,source%id,index,edit,error)
        end if
        if(len(error)==0)call create_design_patch(native%patches,edit,name,error,issue)
        call self%constructed(1,item,'sketch_edge',error,issue)
    end procedure document_sketch_edge

    module procedure document_sketch_data
        type(studio_document_t), pointer :: native
        type(feature_t) :: definition
        character(:), allocatable :: key

        native => self%storage()
        call self%feature(item,definition,key)
        if(.not.self%err%ok)return
        if(len(key)==0)then
            call self%report('sketch_data','Choose a linked sketch.')
            return
        end if
        associate(model=>native%patches%design%model)
            call model%sketch_data(key,points,free_dof,redundant)
            self%err=model%err
            call model%err%reset()
        end associate
    end procedure document_sketch_data

    module procedure document_design_sweep
        type(studio_document_t), pointer :: native

        native => self%storage()
        call self%err%reset()
        if(.not.allocated(native%patches%design))then
            call self%report('design_sweep','Define driving parameters and linked features before running a study.')
            return
        end if
        if(size(parameters)==0.or.size(targets)==0.or. &
            size(samples,1,kind=int64)>operation_memory_budget()/storage_size(0.0_rk)*8/max(1,size(targets)))then
            call self%report('design_sweep','Supply a nonempty study that fits available memory.')
            return
        end if
        associate(model=>native%patches%design%model)
            call model%design_sweep(parameters,samples,targets,results,cancelled)
            self%err=model%err
            call model%err%reset()
        end associate
    end procedure document_design_sweep

    module procedure document_sensitivity
        type(studio_document_t), pointer :: native

        native => self%storage()
        call self%err%reset()
        if(.not.allocated(native%patches%design))then
            call self%report('sensitivity','Define driving parameters and linked features before running a study.')
            return
        end if
        if(size(parameters)==0.or.size(targets)==0.or. &
            size(parameters,kind=int64)>operation_memory_budget()/storage_size(0.0_rk)*8/max(1,size(targets)))then
            call self%report('sensitivity','Supply a nonempty study that fits available memory.')
            return
        end if
        associate(model=>native%patches%design%model)
            call model%sensitivity(parameters,targets,jacobian,steps,cancelled)
            self%err=model%err
            call model%err%reset()
        end associate
    end procedure document_sensitivity

end submodule forcad_studio_document_operations
