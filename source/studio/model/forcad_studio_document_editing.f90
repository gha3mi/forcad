submodule (forcad_studio_document) forcad_studio_document_editing
    use forcad_studio_geometry_ops, only: independent_patch_ids, read_geometry_target, commit_document_transform, commit_patch_reverse, &
        commit_patch_range, commit_patch_section, commit_patch_edge, rename_document_patch, commit_document_visibility
    use forcad_studio_geometry_fit, only: publish_bezier,publish_fit
    use forcad_studio_scene, only: refresh_studio_scene, copy_studio_material
    use forcad_studio_patch, only: native_patch_kind
    use forcad_studio_document_delete, only: delete_document_selection
    use forcad_studio_deform_edit, only: deformation_edit, begin_deformation_edit, apply_deformation_edit
    use forcad_studio_patch_groups, only: commit_multipatch_patch_edits
    use forcad_studio_multipatch_refine, only: edit_document_degree
    use, intrinsic :: iso_c_binding, only: c_double
    implicit none(type, external)
contains

    module procedure publish_object
        integer :: kind,id
        logical :: changed
        type(debug) :: issue
        character(:), allocatable :: error
        type(studio_native_patch) :: batch(1)
        type(studio_document_t), pointer :: native

        native => self%storage()
        if(present(original))then
            if(.not.self%exists(original).or..not.original%is_patch().or. &
                original%rank/=native_patch_kind(geometry))then
                call self%report('replace','Select a patch of the same dimension.')
                return
            end if
            allocate(batch(1)%geometry,source=geometry)
            call commit_multipatch_patch_edits(native%multipatches,0,original%rank,[original%id],batch, &
                'replace',native%patches,changed,error,diagnostic=issue)
            call self%report('replace',error,issue)
            return
        end if
        call native%patches%publish(geometry,name,kind,id,error)
        if(len(error)==0)then
            call item%patch(kind,id)
            call refresh_studio_scene(native%scene,native%patches)
        end if
        call self%report('publish',error)
    end procedure publish_object

    module procedure duplicate_patch
        character(:), allocatable :: error
        integer :: id
        type(studio_document_t), pointer :: native

        native => self%storage()
        if (.not. source%is_patch() .or. .not. self%exists(source)) then
            call self%report('duplicate', 'Choose an existing patch to copy.')
            return
        end if
        call native%patches%add(source%rank,source%id,name,id,error,offset)
        if(len(error)==0)then
            call item%patch(source%rank,id)
            call refresh_studio_scene(native%scene,native%patches)
            call copy_studio_material(native%scene,source%rank,source%id,id)
        end if
        call self%report('duplicate',error)
    end procedure duplicate_patch

    module procedure rename_patch
        character(:), allocatable :: error
        logical :: changed
        type(studio_document_t), pointer :: native

        native => self%storage()
        if (.not. item%is_patch() .or. .not. self%exists(item)) then
            call self%report('rename', 'Choose a patch to rename.')
            return
        end if
        call rename_document_patch(native,item%rank,item%id,name,changed,error)
        call self%report('rename',error)
    end procedure rename_patch

    module procedure remove_one
        integer :: removed
        character(:), allocatable :: error
        type(studio_document_t), pointer :: native

        native => self%storage()
        call delete_document_selection(native,[item],removed,error)
        call self%report('remove',error)
    end procedure remove_one

    module procedure remove_many
        integer :: removed
        character(:), allocatable :: error
        type(studio_document_t), pointer :: native

        native => self%storage()
        error='Choose at least one object to remove.'
        if(items%count()>0)call delete_document_selection(native,items%items(),removed,error)
        call self%report('remove',error)
    end procedure remove_many

    module procedure resolve_members
        character(:), allocatable :: name

        group = merge(item%id,0,item%is_multipatch())
        if ((item%is_patch() .or. group > 0) .and. self%exists(item)) then
            if (associated(self%active)) then
                call read_geometry_target(self%active,item%rank,item%id,group,kind,ids,name)
            else
                call read_geometry_target(self%owned,item%rank,item%id,group,kind,ids,name)
            end if
        else
            kind = 0
            allocate(ids(0))
        end if
    end procedure resolve_members

    module procedure transform_object
        integer :: kind,group
        integer, allocatable :: ids(:)
        type(debug) :: issue
        character(:), allocatable :: error
        logical :: changed
        type(studio_document_t), pointer :: native

        native => self%storage()
        call self%members(item,kind,ids,group)
        call commit_document_transform(native,kind,ids,group,change,changed,error,issue)
        call self%report('transform',error,issue)
    end procedure transform_object

    module procedure transform_objects
        integer :: kind
        integer, allocatable :: ids(:)
        type(debug) :: issue
        character(:), allocatable :: error
        logical :: changed
        type(studio_document_t), pointer :: native

        native => self%storage()
        if(items%count()==1)then
            call self%transform(items%at(1),change)
            return
        end if
        call independent_patch_ids(native,items,kind,ids)
        if(size(ids)==0)then
            call self%report('transform', 'Choose independent patches of one dimension or a single multipatch.')
            return
        end if
        call commit_document_transform(native,kind,ids,0,change,changed,error,issue)
        call self%report('transform',error,issue)
    end procedure transform_objects

    module procedure set_object_visibility
        call edit_visibility(self, [item], visible)
    end procedure set_object_visibility

    module procedure set_selection_visibility
        call edit_visibility(self, items%items(), visible)
    end procedure set_selection_visibility

    subroutine edit_visibility(self, items, visible)
        class(project_document), target, intent(inout) :: self
        type(selection_target_t), intent(in) :: items(:)
        logical, intent(in) :: visible
        integer, allocatable :: targets(:,:), meshes(:)
        logical :: changed
        character(:), allocatable :: error
        type(studio_document_t), pointer :: native

        native => self%storage()
        call native%selection_patch_list(items, targets, meshes)
        if (.not. allocated(targets)) then
            call self%report('set_visibility', 'Choose existing whole patches, multipatches or meshes.')
            return
        end if
        call commit_document_visibility(native, visible, changed, error, patches=targets, meshes=meshes)
        call self%report('set_visibility', error)
    end subroutine edit_visibility

    module procedure reverse_geometry
        character(:), allocatable :: error
        logical :: changed
        type(studio_document_t), pointer :: native

        native => self%storage()
        if (.not. item%is_patch() .or. .not. self%exists(item)) then
            call self%report('reverse', 'Choose a patch to reverse.')
            return
        end if
        call commit_patch_reverse(native,item%rank,item%id,axis,changed,error)
        call self%report('reverse',error)
    end procedure reverse_geometry

    module procedure split_geometry
        integer :: id
        character(:), allocatable :: error
        type(debug) :: issue
        type(studio_document_t), pointer :: native

        native => self%storage()
        if (.not. source%is_patch() .or. .not. self%exists(source)) then
            call self%report('split', 'Choose a patch to split.')
            return
        end if
        call commit_patch_range(native,source%rank,source%id,axis,parameter,parameter,.true.,id,error,diagnostic=issue)
        if(len(error)==0)call item%patch(source%rank,id)
        call self%report('split',error,issue)
    end procedure split_geometry

    module procedure document_bezier
        use forcad_studio_selection, only: move_unique_targets
        type(selection_target_t),allocatable :: items(:)
        type(studio_document_t),pointer :: native
        integer :: selected,first,last,i
        type(debug) :: issue
        character(:), allocatable :: error

        selected=0
        if(present(element))selected=element
        if(.not.source%is_patch().or.(present(element).and.selected<1))then
            call self%report('bezier','Choose one patch and optionally one positive element number.')
            return
        end if
        native=>self%storage()
        call publish_bezier(native,source%rank,source%id,selected,first,last,error,issue)
        if(len(error)==0)then
            allocate(items(last-first+1))
            do i=first,last
                call items(i-first+1)%patch(source%rank,i)
            end do
            call move_unique_targets(items,added)
        end if
        call self%report('bezier',error,issue)
    end procedure document_bezier

    module procedure document_fit_bspline
        call fit_document_patch(self,source,parameters,points,counts,item,.false.,residual)
    end procedure document_fit_bspline

    module procedure document_fit_nurbs
        call fit_document_patch(self,source,parameters,points,counts,item,.true.,residual, &
            max_iterations,tolerance,regularization,damping,weight_regularization)
    end procedure document_fit_nurbs

    subroutine fit_document_patch(self,source,parameters,points,counts,item,rational,residual, &
            max_iterations,tolerance,regularization,damping,weight_regularization)
        class(project_document), target, intent(inout) :: self
        type(selection_target_t), intent(in) :: source
        real(rk), contiguous, intent(in) :: parameters(:,:),points(:,:)
        integer, intent(in) :: counts(:)
        type(selection_target_t), intent(out) :: item
        logical, intent(in) :: rational
        real(rk), optional, intent(out) :: residual
        integer, optional, intent(in) :: max_iterations
        real(rk), optional, intent(in) :: tolerance,regularization,damping,weight_regularization
        type(studio_document_t),pointer :: native
        type(debug) :: issue
        character(:),allocatable :: error,method
        real(rk) :: maximum
        integer :: id

        method=trim(merge('fit_nurbs  ','fit_bspline',rational))
        if(present(residual))residual=0.0_rk
        if(.not.source%is_patch())then
            call self%report(method,'Choose one patch as the fitting basis.')
            return
        end if
        native=>self%storage()
        call publish_fit(native,source%rank,source%id,rational,parameters,points,counts,id,maximum,error,issue, &
            max_iterations,tolerance,regularization,damping,weight_regularization)
        if(len(error)==0)then
            call item%patch(source%rank,id)
            if(present(residual))residual=maximum
        end if
        call self%report(method,error,issue)
    end subroutine fit_document_patch

    module procedure document_extract_edge
        use forcad_studio_selection, only: pick_edge
        integer :: id
        type(debug) :: issue
        type(studio_document_t), pointer :: native
        character(:), allocatable :: error

        if(.not.source%is_patch_feature().or.source%feature/=pick_edge)then
            call self%report('extract_edge','Choose a surface or volume edge.')
            return
        end if
        native=>self%storage()
        call commit_patch_edge(native,source%rank,source%id,source%item,id,error,issue)
        if(len(error)==0)call item%patch(1,id)
        call self%report('extract_edge',error,issue)
    end procedure document_extract_edge

    module procedure extract_geometry
        integer :: id
        character(:), allocatable :: error
        type(debug) :: issue
        type(studio_document_t), pointer :: native

        native => self%storage()
        if (.not. source%is_patch() .or. .not. self%exists(source)) then
            call self%report('extract', 'Choose a patch to extract.')
            return
        end if
        if(present(upper))then
            call commit_patch_range(native,source%rank,source%id,axis,lower,upper,.false.,id,error,diagnostic=issue)
            if(len(error)==0)call item%patch(source%rank,id)
        else
            call commit_patch_section(native,source%rank,source%id,axis,lower,id,error,issue)
            if(len(error)==0)call item%patch(source%rank-1,id)
        end if
        call self%report('extract',error,issue)
    end procedure extract_geometry

    module procedure refine_geometry
        type(debug) :: issue
        character(:), allocatable :: error,operation
        logical :: changed
        integer :: parts,done
        real(c_double) :: budget,bound
        type(studio_document_t), pointer :: native

        if(present(accepted))accepted=0
        if(present(error_bound))error_bound=0.0_rk
        native => self%storage()
        if (.not. item%is_patch() .or. .not. self%exists(item)) then
            call self%report('refine', 'Choose a patch to refine.')
            return
        end if
        if (present(divisions).and.present(tolerance)) then
            call self%report('refine', 'Choose span refinement or degree reduction in a single edit.')
            return
        end if
        operation='elevate_degree'
        parts=1
        budget=0.0_c_double
        if(present(divisions))then
            operation='refine'
            parts=divisions
        else if(present(tolerance))then
            operation='reduce_degree'
            budget=real(tolerance,c_double)
        end if
        call edit_document_degree(native,item%rank,item%id,0,operation,steps,parts,budget,done,bound,changed,error,issue,directions)
        if(present(accepted))accepted=done
        if(present(error_bound))error_bound=real(bound,rk)
        call self%report('refine',error,issue)
    end procedure refine_geometry

    module procedure deform_geometry
        type(deformation_edit) :: edit
        type(debug) :: issue
        character(:), allocatable :: error
        integer :: kind,group
        integer, allocatable :: ids(:)
        logical :: changed
        type(studio_document_t), pointer :: native

        native => self%storage()
        call self%members(item,kind,ids,group)
        call begin_deformation_edit(native,kind,ids,group,edit,error,diagnostic=issue)
        if(len(error)==0)then
            edit%lattice=lattice
            call apply_deformation_edit(native,edit,changed,error,diagnostic=issue)
        end if
        call self%report('deform',error,issue)
    end procedure deform_geometry

    module procedure insert_curve
        call self%publish(geometry,item,name)
    end procedure insert_curve

    module procedure replace_native_curve
        type(selection_target_t) :: updated

        call self%publish(geometry,updated,'',item)
    end procedure replace_native_curve

    module procedure insert_surface
        call self%publish(geometry,item,name)
    end procedure insert_surface

    module procedure replace_native_surface
        type(selection_target_t) :: updated

        call self%publish(geometry,updated,'',item)
    end procedure replace_native_surface

    module procedure insert_volume
        call self%publish(geometry,item,name)
    end procedure insert_volume

    module procedure replace_native_volume
        type(selection_target_t) :: updated

        call self%publish(geometry,updated,'',item)
    end procedure replace_native_volume

end submodule forcad_studio_document_editing
