! Publish a reviewed construction without requiring a viewport or Assistant session.
module studio_construction_transaction
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
    use forcad, only: rk,nurbs_curve,interpolate_curve,curve_interpolation_parameters
    use studio_document, only: studio_document_t
    use studio_document_link_repair, only: document_link_repair,stage_document_link_repair,apply_document_link_repair
    use studio_selection, only: selection_target_t,selection_patch,pick_face,pick_edge
    use studio_presentation_text, only: integer_text,number_text
    use studio_forcad_parameter_parts, only: extract_native_slice
    use studio_forcad, only: studio_native_patch,multipatch_join,loft_operation,sweep_operation,revolve_operation
    use studio_construction, only: profile_dimension,publish_selected_construction,construction_axis, &
        resolve_construction_profile
    use studio_edit_history, only: document_undo_stamp
    use studio_construction_draft, only: construction_draft,prepare_single_draft,prepare_draft
    use studio_multipatch, only: multipatch_draft
    use studio_multipatch_collection, only: publish_constructed_assembly,publish_assembly_extension,save_multipatch
    use studio_single_patch, only: publish_native_patches,single_patch_name,single_patch_lineage, &
        patch_has_source_link,commit_link_detach,copy_single_patch_geometry,read_single_patch_bounds
    use studio_linked_construction, only: linked_recipe_status,linked_current,linked_recipe_t, &
        capture_linked_recipe,stage_linked_result,section_operation
    implicit none(type, external)
    private
    public :: publish_construction_draft,prepare_repair_draft,prepare_canvas_profiles,prepare_curve_sketch,build_curve_sketch
    integer,parameter,public :: curve_sketch_max_sites=128,canvas_join_max_members=12,canvas_loft_max_sections=24
    public :: prepare_canvas_join,prepare_canvas_revolve,prepare_canvas_section,prepare_canvas_boundary
    public :: document_link_repair,stage_document_link_repair,apply_document_link_repair,prepare_detach_draft,revise_canvas_loft

contains

    subroutine prepare_canvas_revolve(document,targets,angle,draft,error)
        type(studio_document_t),intent(inout) :: document
        type(selection_target_t),intent(in) :: targets(:)
        real(rk),intent(in) :: angle
        type(construction_draft),allocatable,intent(out) :: draft
        character(:),allocatable,intent(out) :: error
        type(studio_native_patch) :: candidate
        real(rk) :: origin(3),direction(3)
        integer :: kind

        error='Choose a curve or surface profile and one straight axis, or two axis vertices.'
        if(size(targets)<2.or.size(targets)>3)return
        if(profile_dimension(targets(1))<1.or.profile_dimension(targets(1))>2)return
        call construction_axis(targets(2:),origin,direction,error,document%patches)
        if(len(error)>0)return
        call publish_selected_construction(revolve_operation,targets(:1),'Revolved shape',kind,error, &
            vector=direction,axis_point=origin,angle_degrees=angle,catalog=document%patches,candidate=candidate)
        if(len(error)>0)return
        call prepare_single_draft(draft,candidate,'Revolved shape',0,multipatch_join(),error)
        if(len(error)>0)return
        draft%stamp=document_undo_stamp(document)
        draft%summary='Revolve · '//number_text(angle)//'° around the picked axis'
    end subroutine prepare_canvas_revolve

    subroutine prepare_canvas_section(document,target,axis,fraction,linked,draft,error)
        type(studio_document_t),intent(inout) :: document
        type(selection_target_t),intent(in) :: target
        integer,intent(in) :: axis
        real(rk),intent(in) :: fraction
        logical,intent(in) :: linked
        type(construction_draft),allocatable,intent(out) :: draft
        character(:),allocatable,intent(out) :: error
        type(studio_native_patch) :: candidate
        type(linked_recipe_t) :: recipe
        class(*),allocatable :: source
        real(rk) :: bounds(2,3),parameter
        integer :: result_kind

        error='Choose a surface or volume, an available parameter direction, and a position from zero to one.'
        if(target%category/=selection_patch.or.target%rank<2.or.target%rank>3)return
        if(axis<1.or.axis>target%rank.or..not.ieee_is_finite(fraction))return
        if(fraction<0.0_rk.or.fraction>1.0_rk)return
        if(.not.read_single_patch_bounds(target%rank,target%id,document%patches,bounds))return
        parameter=(1.0_rk-fraction)*bounds(1,axis)+fraction*bounds(2,axis)
        if(linked)then
            call capture_linked_recipe(document%patches,section_operation, &
                [selection_target_t(selection_patch,target%id,target%rank)],recipe,error,axis=axis,parameter=parameter)
            if(len(error)>0)return
            call stage_linked_result(document%patches,recipe,'Section',candidate,result_kind,error)
        else
            call copy_single_patch_geometry(target%rank,target%id,source,document%patches)
            if(.not.allocated(source))return
            call extract_native_slice(source,axis,parameter,candidate%geometry,error)
        end if
        if(len(error)>0)return
        call prepare_single_draft(draft,candidate,'Section',0,multipatch_join(),error)
        if(len(error)>0)return
        draft%stamp=document_undo_stamp(document)
        draft%summary='Section · '//integer_text(nint(100.0_rk*fraction))//'% along the selected direction'
        if(linked)then
            draft%link=recipe
            draft%summary=draft%summary//' · Follows its source'
        end if
    end subroutine prepare_canvas_section

    subroutine prepare_canvas_boundary(document,target,draft,error)
        type(studio_document_t),intent(in) :: document
        type(selection_target_t),intent(in) :: target
        type(construction_draft),allocatable,intent(out) :: draft
        character(:),allocatable,intent(out) :: error
        type(studio_native_patch) :: candidate
        character(:),allocatable :: name

        error='Choose an edge of a surface or volume, or a face of a volume.'
        if(target%category/=selection_patch.or.target%item<1)return
        if(target%rank==3.and.target%feature==pick_face.and.target%item<=6)then
            name='Extracted face'
        else if(target%feature==pick_edge.and.((target%rank==2.and.target%item<=4).or. &
            (target%rank==3.and.target%item<=12)))then
            name='Extracted edge'
        else
            return
        end if
        call resolve_construction_profile(target,candidate,error,document%patches)
        if(len(error)>0)return
        call prepare_single_draft(draft,candidate,name,0,multipatch_join(),error)
        if(len(error)>0)return
        draft%stamp=document_undo_stamp(document)
        draft%summary=name//' · Independent exact NURBS geometry'
    end subroutine prepare_canvas_boundary

    subroutine prepare_canvas_join(document,targets,draft,error)
        type(studio_document_t),intent(in) :: document
        type(selection_target_t),intent(in) :: targets(:)
        type(construction_draft),allocatable,intent(out) :: draft
        character(:),allocatable,intent(out) :: error
        integer :: i,n,rank,id

        n=size(targets)
        error='Choose two to twelve distinct whole patches of the same type.'
        if(n<2.or.n>canvas_join_max_members)return
        rank=targets(1)%rank
        if(rank<1.or.rank>3.or.any(targets%rank/=rank).or.any(targets%category/=selection_patch))return
        if(any(targets%feature/=0).or.any(targets%item/=0).or.any(targets%id<1))return
        do i=2,n
            if(any(targets(:i-1)%id==targets(i)%id))return
        end do
        allocate(draft)
        allocate(draft%patches(n),draft%names(n))
        draft%existing_members=targets%id
        draft%assembly='Joined assembly'
        do i=1,n
            id=targets(i)%id
            call copy_single_patch_geometry(rank,id,draft%patches(i)%geometry,document%patches)
            if(.not.allocated(draft%patches(i)%geometry))then
                error='A selected patch is no longer available.'
                deallocate(draft)
                return
            end if
            draft%names(i)=single_patch_name(rank,id,document%patches)
        end do
        call prepare_draft(draft,[multipatch_join::],[logical::],error)
        if(len(error)>0)then
            deallocate(draft)
            return
        end if
        draft%stamp=document_undo_stamp(document)
        if(draft%ready)draft%summary='Join '//integer_text(n)//' existing patches · '// &
            integer_text(size(draft%joins))//' verified interfaces · Keeps the original patches'
    end subroutine prepare_canvas_join

    subroutine prepare_curve_sketch(document,points,draft,error,start_handle,end_handle)
        type(studio_document_t),intent(in) :: document
        real(rk),intent(in) :: points(:,:)
        type(construction_draft),allocatable,intent(out) :: draft
        character(:),allocatable,intent(out) :: error
        real(rk),optional,intent(in) :: start_handle(3),end_handle(3)
        type(nurbs_curve) :: curve
        type(studio_native_patch) :: candidate

        call build_curve_sketch(points,curve,error,start_handle,end_handle)
        if(len(error)>0)return
        allocate(candidate%geometry,source=curve)
        call prepare_single_draft(draft,candidate,'Sketched curve',0,multipatch_join(),error)
        if(len(error)>0)return
        draft%stamp=document_undo_stamp(document)
        draft%summary='Sketch · '//integer_text(size(points,1))//' points · smooth cubic NURBS'
    end subroutine prepare_curve_sketch

    subroutine build_curve_sketch(points,curve,error,start_handle,end_handle)
        real(rk),intent(in) :: points(:,:)
        type(nurbs_curve),intent(out) :: curve
        character(:),allocatable,intent(out) :: error
        real(rk),optional,intent(in) :: start_handle(3),end_handle(3)
        real(rk),allocatable :: parameters(:),first(:),last(:)
        integer :: n

        n=size(points,1)
        error='Choose two to 128 distinct consecutive points in model space.'
        if(n<2.or.n>curve_sketch_max_sites.or.size(points,2)/=3)return
        parameters=curve_interpolation_parameters(points,centripetal=.true.)
        if(size(parameters)/=n)return
        if(present(start_handle))first=3.0_rk*(start_handle-points(1,:))/parameters(2)
        if(present(end_handle))last=3.0_rk*(points(n,:)-end_handle)/(1.0_rk-parameters(n-1))
        curve=interpolate_curve(points,first,last,centripetal=.true.)
        error='ForCAD could not construct this curve. Try points or handles that are closer together.'
        if(.not.curve%err%ok.or..not.curve%is_valid())return
        error=''
    end subroutine build_curve_sketch

    subroutine prepare_canvas_profiles(document,targets,sweep,flip_last,draft,error)
        type(studio_document_t),intent(inout) :: document
        type(selection_target_t),intent(in) :: targets(:)
        logical,intent(in) :: sweep,flip_last
        type(construction_draft),allocatable,intent(out) :: draft
        character(:),allocatable,intent(out) :: error
        type(studio_native_patch) :: candidate
        integer,allocatable :: axes(:,:)
        integer :: kind,rank,n,i
        character(:),allocatable :: name

        n=size(targets)
        if(sweep)then
            error='Pick a curve or surface first, then Shift-click one curve or edge for the path.'
            if(n/=2)return
            if(profile_dimension(targets(2))/=1)return
            name='Sweep'
            call publish_selected_construction(sweep_operation,targets(:1),name,kind,error,spine=targets(2), &
                catalog=document%patches,candidate=candidate)
        else
            error='Pick two to twenty-four curves or faces in loft order.'
            if(n<2.or.n>canvas_loft_max_sections)return
            rank=profile_dimension(targets(1))
            error='Choose all curves or all surfaces or faces, in their loft order.'
            if(rank<1.or.rank>2)return
            do i=2,n
                if(profile_dimension(targets(i))/=rank)return
            end do
            name='Loft'
            allocate(axes(rank,n),source=1)
            if(rank==2)axes(2,:)=2
            if(flip_last)axes(1,n)=-1
            call publish_selected_construction(loft_operation,targets,name,kind,error,catalog=document%patches, &
                match_sections=.true.,orientations=axes,candidate=candidate)
        end if
        if(len(error)>0)return
        call prepare_single_draft(draft,candidate,name,0,multipatch_join(),error)
        if(len(error)>0)return
        draft%stamp=document_undo_stamp(document)
        if(sweep)then
            draft%summary='Profile: '//single_patch_name(targets(1)%rank,targets(1)%id,document%patches)//' · Path: '// &
                single_patch_name(targets(2)%rank,targets(2)%id,document%patches)
        else
            draft%loft_targets=targets
            draft%loft_flipped=flip_last
            draft%summary='Loft · '//integer_text(n)//' ordered sections · Last: '// &
                single_patch_name(targets(n)%rank,targets(n)%id,document%patches)
            if(flip_last)draft%summary=draft%summary//' · last section U reversed'
        end if
    end subroutine prepare_canvas_profiles

    subroutine revise_canvas_loft(document,current,draft,error)
        type(studio_document_t),intent(inout) :: document
        type(construction_draft),intent(in) :: current
        type(construction_draft),allocatable,intent(out) :: draft
        character(:),allocatable,intent(out) :: error

        error='Reopen a current canvas loft preview before changing the section direction.'
        if(.not.allocated(current%loft_targets).or.current%stamp/=document_undo_stamp(document))return
        call prepare_canvas_profiles(document,current%loft_targets,.false.,.not.current%loft_flipped,draft,error)
    end subroutine revise_canvas_loft

    subroutine prepare_detach_draft(document,kind,id,draft,error)
        type(studio_document_t),intent(in) :: document
        integer,intent(in) :: kind,id
        type(construction_draft),allocatable,intent(out) :: draft
        character(:),allocatable,intent(out) :: error

        error='Choose a result that follows a linked source.'
        if(.not.patch_has_source_link(document%patches,kind,id))return
        allocate(draft)
        allocate(draft%patches(0),draft%outlines(0),draft%names(0),draft%joins(0))
        draft%assembly=''
        draft%lower=0.0_rk
        draft%upper=0.0_rk
        draft%kind=kind
        draft%detached_id=id
        draft%detached_lineage=single_patch_lineage(document%patches,kind,id)
        draft%stamp=document_undo_stamp(document)
        draft%summary='Make '//single_patch_name(kind,id,catalog=document%patches)//' independent · Shape, mesh and joins stay'
        draft%ready=.true.
        error=''
    end subroutine prepare_detach_draft

    subroutine prepare_repair_draft(document,kind,id,slots,replacements,draft,error)
        type(studio_document_t),intent(inout) :: document
        integer,intent(in) :: kind,id,slots(:)
        type(selection_target_t),intent(in) :: replacements(:)
        type(construction_draft),allocatable,intent(out) :: draft
        character(:),allocatable,intent(out) :: error
        type(document_link_repair),allocatable :: repair
        type(studio_native_patch) :: candidate
        integer :: i

        allocate(repair)
        call stage_document_link_repair(document,kind,id,slots,replacements,repair,candidate,error)
        if(len(error)>0)return
        call prepare_single_draft(draft,candidate,single_patch_name(kind,id,catalog=document%patches), &
            0,multipatch_join(),error)
        if(len(error)>0)return
        draft%summary='Rebuild '//draft%summary//' · '
        do i=1,min(3,size(slots))
            if(i>1)draft%summary=draft%summary//'; '
            draft%summary=draft%summary//'source '//integer_text(slots(i))//' becomes '// &
                single_patch_name(replacements(i)%rank,replacements(i)%id,catalog=document%patches)
        end do
        if(size(slots)>3)draft%summary=draft%summary//'; +'//integer_text(size(slots)-3)//' more'
        draft%repaired_id=id
        call move_alloc(repair,draft%repair)
    end subroutine prepare_repair_draft

    subroutine publish_construction_draft(document,draft,group,kind,id,error)
        type(studio_document_t),intent(inout) :: document
        type(construction_draft),intent(in) :: draft
        integer,intent(out) :: group,kind,id
        character(:),allocatable,intent(out) :: error
        type(multipatch_draft) :: joined
        integer :: i

        group=0
        kind=0
        id=0
        error='The construction preview changed. Preview the intended design again before Apply.'
        if(draft%stamp/=document_undo_stamp(document))return
        error=draft%summary
        if(.not.draft%ready)return
        if(allocated(draft%repair))then
            call apply_document_link_repair(document,draft%repair,error)
            if(len(error)==0)then
                kind=draft%kind
                id=draft%repaired_id
            end if
        else if(draft%detached_id>0)then
            call commit_link_detach(document%patches,draft%kind,draft%detached_id,draft%detached_lineage,error)
            if(len(error)==0)then
                kind=draft%kind
                id=draft%detached_id
            end if
        else if(allocated(draft%existing_members))then
            joined%kind=draft%kind
            joined%name=draft%assembly
            joined%members=draft%existing_members
            joined%joins=draft%joins
            do i=1,size(joined%joins)
                joined%joins(i)%patch_a=joined%members(joined%joins(i)%patch_a)
                joined%joins(i)%patch_b=joined%members(joined%joins(i)%patch_b)
            end do
            call save_multipatch(document%multipatches,group,joined,error,catalog=document%patches,meshes=document%meshes)
            if(len(error)==0)kind=draft%kind
        else if(draft%extension_group>0)then
            group=draft%extension_group
            if(allocated(draft%link%profiles))then
                call publish_assembly_extension(document%multipatches,group,draft%patches,draft%names,draft%extension_join, &
                    id,error,document%patches,document%meshes,link=draft%link)
            else
                call publish_assembly_extension(document%multipatches,group,draft%patches,draft%names,draft%extension_join, &
                    id,error,document%patches,document%meshes)
            end if
            if(len(error)==0)kind=3
        else if(len(draft%assembly)>0)then
            call publish_constructed_assembly(document%multipatches,draft%assembly,draft%patches,draft%names,draft%joins, &
                group,error,catalog=document%patches)
            if(len(error)==0)kind=draft%kind
        else if(allocated(draft%link%profiles))then
            error='A linked source changed. Preview the construction again before Apply.'
            if(linked_recipe_status(document%patches,draft%link)/=linked_current)return
            call publish_native_patches(draft%patches,draft%names,kind,id,error,operation='linked construction', &
                catalog=document%patches,link=draft%link)
        else
            call publish_native_patches(draft%patches,draft%names,kind,id,error,operation='construction',catalog=document%patches)
        end if
    end subroutine publish_construction_draft

end module studio_construction_transaction
