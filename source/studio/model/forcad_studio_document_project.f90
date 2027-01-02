submodule (forcad_studio_document) forcad_studio_document_project
    use forcad_studio_edit_history, only: document_undo_stamp, document_can_redo, prune_document_redo, &
        undo_document_edit, redo_document_edit, document_undo_result_t
    use forcad_studio_project_file, only: reset_project_document, open_project_document, save_project_document
    use forcad_studio_patch, only: patch_inspection
    implicit none(type, external)
contains

    module procedure report_document
        type(studio_document_t), pointer :: native

        native => self%storage()
        call self%err%reset()
        if(present(issue))self%err=issue
        if(len(error)>0.and..not.self%err%has_error())then
            call self%err%set(code=2250,category='workspace',location='document%'//method,severity=debug_error, &
                message=error,suggestion='Check the operation inputs and the active project.')
        end if
        if(.not.self%err%has_error())call prune_document_redo(native)
    end procedure report_document

    module procedure initialize_document
        type(studio_document_t), pointer :: native

        native => self%storage()
        call reset_project_document(native,.false.)
        if(associated(self%live_view))call restore_project_view(self%live_view)
        call native%set_directory(folder)
        native%document_started=.true.
        call native%mark_saved()
        call self%err%reset()
    end procedure initialize_document

    module procedure open_document
        character(:), allocatable :: error
        type(studio_document_t), pointer :: native

        native => self%storage()
        call open_project_document(native,path,error)
        if(len(error)==0)then
            native%document_started=.true.
            if(associated(self%live_view))call restore_project_view(self%live_view,native%view)
        end if
        call self%report('open',error)
    end procedure open_document

    module procedure save_document
        character(:), allocatable :: destination,error
        type(studio_document_t), pointer :: native

        native => self%storage()
        destination=self%path()
        if(present(path))destination=path
        error='Choose a file for the new project.'
        if(associated(self%live_view))native%view=self%live_view
        if(len_trim(destination)>0)call save_project_document(native,destination,error,.true.)
        call self%report('save',error)
    end procedure save_document

    module procedure document_path
        path = ''
        if (associated(self%active)) then
            if (allocated(self%active%project_path)) path = self%active%project_path
        else
            if (allocated(self%owned%project_path)) path = self%owned%project_path
        end if
    end procedure document_path

    module procedure project_revision
        use forcad_studio_selection, only: selection_control

        if (present(item)) then
            stamp = -1_int64
            if(item%is_mesh().or.item%is_multipatch())then
                if(associated(self%active))then
                    stamp=self%active%field_revision(item)
                else
                    stamp=self%owned%field_revision(item)
                end if
                return
            end if
            if (item%category /= selection_patch .and. item%category /= selection_control) return
            if (.not. self%exists(item)) return
            if (associated(self%active)) then
                stamp = self%active%patches%patch_revision(item%rank,item%id)
            else
                stamp = self%owned%patches%patch_revision(item%rank,item%id)
            end if
        else if (associated(self%active)) then
            stamp = document_undo_stamp(self%active)
        else
            stamp = document_undo_stamp(self%owned)
        end if
    end procedure project_revision

    module procedure document_exists
        use forcad_studio_selection, only: selection_control
        type(patch_inspection) :: metadata

        found=.false.
        if(item%id<1)return
        associate(id=>item%id,rank=>item%rank,part=>item%part,index=>item%item)
            select case(item%category)
            case(selection_patch,selection_control)
                if(.not.(item%is_patch().or.item%is_patch_feature().or.item%is_control()))return
                if(.not.self%has_patch(rank,id))return
                if(present(revision))then
                    if(self%patches%patch_revision(rank,id)/=revision)return
                end if
                if(item%is_control())then
                    ! Read only the shape, never copy a control net to check one index.
                    call self%patches%inspect(rank,id,metadata,0,0,0,0)
                    found=metadata%valid.and.index<=metadata%control_count
                else
                    found=.true.
                end if
            case(selection_assembly)
                if(id>count_multipatches(self%multipatches))return
                if(present(revision))then
                    if(.not.item%is_multipatch().or.revision<0)return
                    if(revision/=self%field_revision(item))return
                end if
                found=item%is_multipatch()
                if(item%is_shared_control())then
                    associate(info=>self%multipatches%groups(id)%validation)
                        found=info%valid.and.index<=info%shared_controls
                    end associate
                end if
            case(selection_mesh)
                if(.not.self%mesh_valid(id))return
                if(present(revision))then
                    if(self%meshes(id)%content_revision/=revision)return
                end if
                found=item%is_mesh()
                if(.not.item%is_cell())return
                associate(mesh=>self%meshes(id))
                    if(mesh%kind/=3.and.item%feature/=0)return
                    if(part>size(mesh%parts))return
                    if(.not.allocated(mesh%parts(part)%cells))return
                    found=index<=size(mesh%parts(part)%cells,1)
                end associate
            case default
                return
            end select
        end associate
    end procedure document_exists

    module procedure count_patches
        if (associated(self%active)) then
            n = live_patch_count(self%active, rank)
        else
            n = live_patch_count(self%owned, rank)
        end if
    end procedure count_patches

    integer function live_patch_count(native, rank) result(n)
        type(studio_document_t), intent(in) :: native
        integer, optional, intent(in) :: rank
        integer :: k, id

        n = 0
        do k = 1, 3
            if (present(rank)) then
                if (k /= rank) cycle
            end if
            do id = 1, native%patches%patch_count(k)
                if (native%has_patch(k,id)) n = n + 1
            end do
        end do
    end function live_patch_count

    module procedure inspect_document
        type(patch_inspection) :: info
        type(studio_document_t), pointer :: native

        native => self%storage()
        call self%err%reset()
        if(item%is_patch().and.self%exists(item))then
            call native%patches%inspect(item%rank,item%id,info,0,0,0,0)
        end if
        if(.not.info%valid)then
            call self%report('inspect','Choose an existing patch.')
            return
        end if
        if(present(name))name=native%patches%patch_name(item%rank,item%id)
        if(present(degree))degree=info%degree
        if(present(controls))controls=info%control_counts
        if(present(bounds))bounds=info%bounds
        if(present(wrap))wrap=info%wrap
        if(present(coordinate_count))coordinate_count=info%coordinate_count
        if(present(knot_counts))knot_counts=info%knot_counts
        if(present(order))order=merge(info%degree+1,0,[1,2,3]<=item%rank)
    end procedure inspect_document

    module procedure has_undo
        available = self%revision() > 0
    end procedure has_undo

    module procedure has_redo
        if (associated(self%active)) then
            available = document_can_redo(self%active)
        else
            available = document_can_redo(self%owned)
        end if
    end procedure has_redo

    module procedure undo_edit
        type(document_undo_result_t) :: result
        type(studio_document_t), pointer :: native

        native => self%storage()
        call undo_document_edit(native,result)
        call self%err%reset()
        if(.not.result%changed.and.len(result%message)>0)call self%report('undo',result%message)
    end procedure undo_edit

    module procedure redo_edit
        logical :: changed
        character(:), allocatable :: error
        type(studio_document_t), pointer :: native

        native => self%storage()
        changed=redo_document_edit(native,error)
        call self%err%reset()
        if(.not.changed.and.len(error)>0)call self%report('redo',error)
    end procedure redo_edit

    module procedure document_units
        use forcad_studio_units, only: model_units, display_units
        type(studio_document_t), pointer :: native

        native => self%storage()
        call self%err%reset()
        if(present(model))model=trim(model_units(native%model_unit))
        if(present(display))display=trim(display_units(native%display_unit))
    end procedure document_units

    module procedure document_set_units
        use forcad_studio_units, only: model_units, display_units
        integer :: m,d
        character(:), allocatable :: error
        type(studio_document_t), pointer :: native

        native => self%storage()
        call self%err%reset()
        m=native%model_unit
        d=native%display_unit
        if(present(model))m=findloc(model_units,model,dim=1)-1
        if(present(display))d=findloc(display_units,display,dim=1)-1
        if(.not.native%change_units(m,d,error))then
            if(len(error)>0)call self%report('set_units',error)
            return
        end if
        call prune_document_redo(native)
    end procedure document_set_units

    module procedure document_frame_count
        type(studio_document_t), pointer :: native

        native => self%storage()
        call self%err%reset()
        count=native%frames%count()
    end procedure document_frame_count

    module procedure document_frame
        type(studio_document_t), pointer :: native
        integer :: i

        native => self%storage()
        call self%err%reset()
        i=native%frames%active
        if(present(index))i=index
        if(i<0.or.i>native%frames%count())then
            call self%report('frame','Choose World (0) or an existing working frame.')
            return
        end if
        placement=native%frames%placement_at(i)
        if(present(name))name=native%frames%name_at(i)
    end procedure document_frame

    module procedure document_add_frame
        type(studio_document_t), pointer :: native
        character(:), allocatable :: error
        type(frame_collection) :: next

        native => self%storage()
        call self%err%reset()
        next=native%frames
        if(.not.next%append(name,placement))then
            call self%report('add_frame','Supply a unique name and a valid coordinate frame.')
            return
        end if
        if(native%commit_frames(next,'Add working frame',error))then
            call prune_document_redo(native)
        else
            call self%report('add_frame',error)
        end if
    end procedure document_add_frame

    module procedure document_activate_frame
        type(studio_document_t), pointer :: native

        native => self%storage()
        call self%err%reset()
        if(.not.native%activate_frame(native%frames%index_of(name)))then
            call self%report('activate_frame','Could not activate the requested working frame.')
        else
            call prune_document_redo(native)
        end if
    end procedure document_activate_frame

    module procedure document_rename_parameter
        use forcad_studio_parametric, only: manage_parameter
        integer :: source
        logical :: changed
        type(studio_document_t), pointer :: native
        character(:), allocatable :: error
        type(debug) :: issue

        native => self%storage()
        call self%err%reset()
        source=id
        call manage_parameter(native,'rename',source,name,'','',native%display_unit,changed,error,diagnostic=issue)
        call self%report('rename_parameter',error,issue)
    end procedure document_rename_parameter

    module procedure document_duplicate_parameter
        use forcad_studio_parametric, only: manage_parameter
        integer :: source
        logical :: changed
        type(studio_document_t), pointer :: native
        character(:), allocatable :: error
        type(debug) :: issue

        native => self%storage()
        call self%err%reset()
        source=id
        call manage_parameter(native,'duplicate',source,name,'','',native%display_unit,changed,error,diagnostic=issue)
        call self%report('duplicate_parameter',error,issue)
        copy=merge(source,0,changed)
    end procedure document_duplicate_parameter

    module procedure document_delete_parameter
        use forcad_studio_parametric, only: manage_parameter
        integer :: source
        logical :: changed
        type(studio_document_t), pointer :: native
        character(:), allocatable :: error
        type(debug) :: issue

        native => self%storage()
        call self%err%reset()
        source=id
        call manage_parameter(native,'delete',source,'','','',native%display_unit,changed,error,diagnostic=issue)
        call self%report('delete_parameter',error,issue)
    end procedure document_delete_parameter

    module procedure document_export_fortran
        use forcad_studio_fortran_export, only: export_project_fortran
        type(studio_document_t), pointer :: native
        character(:), allocatable :: error

        native => self%storage()
        call self%err%reset()
        if(.not.(len_trim(path)>4.and.index(trim(path),'.f90',back=.true.)==len_trim(path)-3))then
            call self%report('export_fortran','Choose a Fortran source file ending in .f90.')
            return
        end if
        call export_project_fortran(native,path,error)
        if(len(error)>0)call self%report('export_fortran',error)
    end procedure document_export_fortran

    module procedure document_measure_vertices
        use forcad_studio_measurements, only: measure_vertices
        type(frame_t) :: basis
        type(studio_document_t), pointer :: native
        type(debug) :: issue
        character(:), allocatable :: error

        native => self%storage()
        call self%err%reset()
        basis=native%frames%current()
        if(present(placement))basis=placement
        if(.not.basis%is_valid().or..not.native%exists(first).or..not.native%exists(last))then
            call self%report('measure_vertices','Choose two existing vertices and a valid reference frame.')
            return
        end if
        call measure_vertices(native,[first,last],basis,native%display_unit,components,distance,error,diagnostic=issue)
        if(len(error)>0)call self%report('measure_vertices',error,issue)
    end procedure document_measure_vertices

    module procedure document_closest_point
        use forcad_studio_measurements, only: closest_in_frame
        use forcad_studio_selection, only: pick_edge, pick_face
        use forcad_studio_patch, only: patch_projection
        type(frame_t) :: basis
        type(patch_projection) :: hit
        logical :: inside
        integer :: side,edge
        type(studio_document_t), pointer :: native
        type(debug) :: issue
        character(:), allocatable :: error

        native => self%storage()
        call self%err%reset()
        basis=native%frames%current()
        if(present(placement))basis=placement
        inside=.false.
        if(present(interior))inside=interior
        side=merge(item%item,0,item%feature==pick_face)
        edge=merge(item%item,0,item%feature==pick_edge)
        if(.not.basis%is_valid().or..not.native%exists(item).or.item%category/=selection_patch.or. &
            (.not.item%is_patch().and.side==0.and.edge==0).or.(inside.and.(item%rank/=3.or..not.item%is_patch())))then
            call self%report('closest_point','Choose a valid patch, face or edge. Interior search requires a whole volume.')
            return
        end if
        call closest_in_frame(native,item%rank,item%id,side,inside,basis,native%display_unit,query,hit,position, &
            components,error,issue,edge=edge)
        if(len(error)>0)then
            call self%report('closest_point',error,issue)
            return
        end if
        if(present(parameters))parameters=hit%parameters
        if(present(face))face=hit%face
    end procedure document_closest_point

    module procedure document_probe
        use forcad_studio_measurements, only: probe_in_frame
        use forcad_studio_patch, only: single_patch_info
        type(frame_t) :: basis
        type(single_patch_info) :: info
        real(rk) :: uvw(3),partials(3,3)
        type(studio_document_t), pointer :: native

        native => self%storage()
        call self%err%reset()
        basis=native%frames%current()
        if(present(placement))basis=placement
        if(.not.basis%is_valid().or..not.item%is_patch().or.size(normalized)/=item%rank.or..not.native%exists(item))then
            call self%report('probe','Supply a patch and one normalized value per parameter direction.')
            return
        end if
        uvw=0
        uvw(:item%rank)=normalized
        call native%patches%read_info(item%rank,uvw,1,info,item%id)
        if(.not.info%valid)then
            call self%report('probe','Could not evaluate the selected patch.',info%diagnostic)
            return
        end if
        call probe_in_frame(info,basis,native%model_unit,native%display_unit,point,partials)
        if(present(derivatives))derivatives=partials
        if(present(parameters))parameters=info%parameters
    end procedure document_probe

end submodule forcad_studio_document_project
