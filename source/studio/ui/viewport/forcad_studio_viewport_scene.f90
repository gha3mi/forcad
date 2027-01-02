module forcad_studio_viewport_scene
    use forcad_studio_view_options, only: opt_vertex,opt_snap,opt_control,opt_edge
    use forcad_core, only: cad_grid => grid, plane_axes, rk, surface_workspace
    use forcad_studio_core_transforms, only: studio_native_patch
    use forcad_studio_core_data, only: sample_patch_geometry
    use forcad_studio_core_edits, only: replace_native_controls
    use forcad_studio_patch, only: reference_grid_counts, single_patch_controls, patch_projection, control_snap_tolerance, &
        single_patch_scene
    use forcad_studio_multipatch_tools, only: set_control_displacement, multipatch_controls_t, multipatch_control_preview_t, &
        read_document_multipatch_controls, joined_patch_assembly, assembly_control_id, preview_document_multipatch_controls, &
        set_multipatch_control_displacement, assembly_control_ids
    use forcad_studio_knot_interaction, only: knot_edit_in_progress
    use forcad_studio_state, only: live_patch_grid, viewport_wireframe, studio_t, dp, scene_patch_drawn, &
        clear_control_dependency_preview, selected_patch_controls
    use forcad_studio_display_cache, only: projected_patch,cluster_width,viewport_shadow_cache
    use forcad_studio_edit_history,only: document_undo_stamp
    use forcad_studio_refinement, only: display_grid_current
    use forcad_studio_commands, only: parameter_lines_layer, grid_snap, closest_snap, control_free_axes
    use, intrinsic :: iso_fortran_env,only: int64
    use forcad_studio_patch_groups, only: multipatch_undo_stamp, count_multipatches, multipatch_contains
    use forcad_studio_viewport_camera, only: screen_drag_offset, prepare_camera, workspace_view_hit, &
        in_drawable_view, project_viewport_box, viewport_clip_intersects, viewport_preview_raster, viewport_thread_count
    use forcad_studio_selection, only: pick_automatic, pick_face, pick_edge, pick_vertex, pick_control_points, pick_multipatch, &
        edge_total, patch_edge_boundaries, selection_target_t, selection_patch,selection_control,selection_assembly
    use forcad_studio_scene, only: studio_scene_t, scene_has_entry, effective_material
    use forcad_studio_viewport_mesh, only: mesh_replaces_patch_fill,mesh_covered_patches,pick_mesh_cell
    use forcad_studio_viewport_shapes, only: project_points, project_into, nearest_curve_parameter, &
        nearest_quad_point, pick_sample_grid, nearest_projected_segment
    use forcad_render, only: camera_t => camera, ray_hit, &
        default_raster
    implicit none(type, external)
    private

    public :: prepare_display_index,cad_pick_state
    public :: projected_patch, project_scene, active_patch_visible, has_controls, has_slice, show_volume_slice
    public :: update_control_dependency_preview,control_drag_matches
    public :: pick_scene_patch, pick_live_viewport, begin_live_control_drag, update_live_control_drag, viewport_feature_text
    public :: corner_sample, edge_total, edge_samples, pick_control_point, opaque_patch_depth
    public :: projected_control_patch, project_selected_controls, pick_selected_control, selected_controls_available
    public :: viewport_patch_target, multipatch_control_scope, project_shared_controls, pick_shared_control
    public :: shared_control_position,viewport_control_position, project_control_dependencies
    public :: projected_edge, projected_edge_range, projected_face_axes, face_opacity
    public :: pick_automatic, pick_face, pick_edge, pick_vertex, pick_control_points

    real(dp), parameter :: control_drag_slop=3.0_dp
    type :: projected_control_patch
        real(dp),allocatable :: points(:,:)
        integer,allocatable :: shared_ids(:)
        integer :: kind,id,counts(3)
        logical :: focused
    end type projected_control_patch

    type :: patch_display_selection
        logical :: patch=.false.,member=.false.
        integer :: features(3)=0
    end type patch_display_selection

contains

    ! Group neighbors in catalog order. Preserve the original draw order and
    ! tie breaking, and never reject a group with an unknown world extent.
    subroutine prepare_display_index(s)
        type(studio_t),intent(inout) :: s
        integer(int64) :: key(2)
        integer :: kind,first,last,i,n,group

        if(.not.s%display%geometry)return
        key=[s%document%document_revision,document_undo_stamp(s%document)]
        if(all(s%display_cache%catalog_key==key))return
        s%display_cache%catalog_key=key
        do kind=1,3
            associate(index=>s%display_cache%catalog(kind),catalog=>s%document%scene%catalog(kind))
                if(allocated(index%groups))deallocate(index%groups)
                if(.not.allocated(catalog%entries))cycle
                n=size(catalog%entries)
                if(n<cluster_width)cycle
                allocate(index%groups(1+(n-1)/cluster_width))
                do group=1,size(index%groups)
                    first=1+(group-1)*cluster_width
                    last=min(first+cluster_width-1,n)
                    associate(box=>index%groups(group))
                        box%lower=huge(1.0_dp)
                        box%upper=-huge(1.0_dp)
                        do i=first,last
                            associate(patch=>catalog%entries(i)%patch)
                                if(.not.allocated(patch%controls))exit
                                box%lower=min(box%lower,patch%world_bounds(:,1))
                                box%upper=max(box%upper,patch%world_bounds(:,2))
                            end associate
                        end do
                        box%bounded=i>last
                    end associate
                end do
            end associate
        end do
    end subroutine

    subroutine project_scene(s,camera,objects,preview,clip,display,highlights,covered,snap_targets,projected_points,indexed,pointer_query,marked_only)
        type(studio_t), intent(in) :: s
        type(camera_t), intent(in) :: camera
        type(projected_patch), allocatable, intent(inout) :: objects(:)
        logical,intent(in),optional :: preview
        real(dp),intent(in),optional :: clip(4)
        logical,intent(in),optional :: display,highlights,snap_targets,indexed,pointer_query,marked_only
        integer(int64),intent(out),optional :: projected_points
        logical,intent(in),optional :: covered(:,:)
        integer,allocatable :: targets(:,:),edit_slots(:)
        real(dp),allocatable :: screen_spans(:)
        type(patch_display_selection),allocatable :: selection(:,:)
        integer(int64) :: point_count
        integer :: kind,variant,n,side,i,threads
        real(dp) :: bounds(4),span,spacing
        logical :: moving,refined,preview_active,rendering,mark_selection,light

        logical :: snapping,edited,query
        integer :: edit_kind,slot,group,first,last
        logical :: clustered,needs_marks,marks_only

        if(allocated(objects))deallocate(objects)
        snapping=.false.
        if(present(snap_targets))snapping=snap_targets
        preview_active=.false.
        if(present(preview))preview_active=preview
        rendering=.false.
        if(present(display))rendering=display
        query=snapping
        if(present(pointer_query))query=pointer_query
        mark_selection=.true.
        if(present(highlights))mark_selection=highlights
        light=rendering.and.viewport_preview_raster(s)
        spacing=s%viewport_quality%spacing
        if(light)spacing=min(spacing,huge(spacing)/max(1.0_dp,s%navigation_scale))*s%navigation_scale
        ! Avoid a full catalog-sized selection mask when nothing can be marked.
        needs_marks=s%selection%count()>0
        if(.not.s%selection%is_set())needs_marks=s%selected_multipatch/=0.or. &
            (s%selected_mesh==0.and.s%live_scene%valid)
        marks_only=.false.
        if(present(marked_only))marks_only=marked_only
        if((present(covered).or.marks_only).and.needs_marks)call build_patch_selection(s,selection)
        edit_kind=0
        if(rendering.and.s%display%geometry)then
            if(allocated(s%deformation%draft))then
                associate(d=>s%deformation%draft)
                    if(d%samples_current)then
                        edit_kind=d%kind
                        allocate(edit_slots(size(s%document%scene%catalog(edit_kind)%entries)),source=0)
                        do i=1,size(d%ids)
                            edit_slots(d%ids(i))=i
                        end do
                    end if
                end associate
            else if((s%control_dragging.or.s%control_fields%editing).and.allocated(s%control_dependency_source%grids))then
                edit_kind=s%control_drag%kind
                allocate(edit_slots(size(s%document%scene%catalog(edit_kind)%entries)),source=0)
                do i=1,size(s%control_dependency_source%grids)
                    edit_slots(s%control_dependency_source%grids(i)%id)=i
                end do
            else if(allocated(s%knot_drag_grid%points))then
                if(knot_edit_in_progress(s))then
                    edit_kind=s%entity_kind
                    allocate(edit_slots(size(s%document%scene%catalog(edit_kind)%entries)),source=0)
                    edit_slots(s%knot_drag_grid%id)=-1
                end if
            end if
        end if
        clustered=.false.
        if(present(indexed))clustered=indexed.and.rendering.and.present(clip).and..not.preview_active
        ! Reuse the renderer's conservative control bounds for cursor queries
        ! only while the index belongs to the current document and edit.
        if (query.and.present(clip).and..not.preview_active) then
            clustered=all(s%display_cache%catalog_key==[s%document%document_revision,document_undo_stamp(s%document)])
        end if
        ! Reserve only lightweight indices from catalog sizes. Counting visible
        ! patches here would read every entry, including offscreen clusters.
        n=0
        if(s%display%geometry)then
            do kind=1,size(s%document%scene%catalog)
                associate(catalog=>s%document%scene%catalog(kind))
                    if(allocated(catalog%entries))n=n+size(catalog%entries)
                end associate
            end do
            if(s%isolation%count()>0)n=min(n,s%isolation%count())
        end if
        allocate(targets(2,n))
        if(rendering)allocate(screen_spans(size(targets,2)))
        n=0
        if(s%display%geometry)then
            do kind=1,size(s%document%scene%catalog)
                if(.not.allocated(s%document%scene%catalog(kind)%entries))cycle
                do first=1,size(s%document%scene%catalog(kind)%entries),cluster_width
                    last=min(first+cluster_width-1,size(s%document%scene%catalog(kind)%entries))
                    if(clustered.and.kind/=edit_kind.and.allocated(s%display_cache%catalog(kind)%groups))then
                        group=1+(first-1)/cluster_width
                        associate(box=>s%display_cache%catalog(kind)%groups(group))
                            if(box%bounded)then
                                bounds=project_viewport_box(camera,box%lower,box%upper)
                                if(.not.viewport_clip_intersects(bounds,clip))cycle
                            end if
                        end associate
                    end if
                    do variant=first,last
                        if(marks_only.and..not.all(s%canvas_gesture%viewport_hover(:2)==[kind,variant]))then
                            if(.not.allocated(selection))cycle
                            if(.not.(selection(variant,kind)%patch.or.selection(variant,kind)%member))cycle
                        end if
                        if(.not.scene_patch_drawn(s,kind,variant))cycle
                        if(snapping)then
                            if(s%live_scene%valid.and.kind==s%live_scene%dimension.and.variant==s%live_scene%variant)cycle
                            if(multipatch_contains(s%document%multipatches,s%selected_multipatch,kind,variant))cycle
                        end if
                        edited=.false.
                        if(kind==edit_kind)edited=edit_slots(variant)/=0
                        if(present(covered).and..not.edited)then
                            if(covered(variant,kind))then
                                if(s%live_scene%dimension/=kind.or.s%live_scene%variant/=variant)then
                                    if(.not.allocated(selection))cycle
                                    associate(mark=>selection(variant,kind))
                                        if(.not.any(mark%features/=0))then
                                            if(.not.(rendering.and.s%layers(parameter_lines_layer).and.(mark%patch.or.mark%member)))cycle
                                        end if
                                    end associate
                                end if
                            end if
                        end if
                        span=huge(1.0_dp)
                        if((present(clip).or.rendering).and..not.preview_active.and..not.edited)then
                            associate(patch=>s%document%scene%catalog(kind)%entries(variant)%patch)
                                if(allocated(patch%controls))then
                                    bounds=project_viewport_box(camera,patch%world_bounds(:,1),patch%world_bounds(:,2))
                                    if(present(clip))then
                                        if(.not.viewport_clip_intersects(bounds,clip))cycle
                                    end if
                                    if(rendering)span=maxval(bounds(3:)-bounds(:2))
                                end if
                            end associate
                        end if
                        n=n+1
                        targets(:,n)=[kind,variant]
                        if(rendering)screen_spans(n)=span
                    end do
                end do
            end do
        end if
        point_count=0_int64
        allocate(objects(n+merge(1,0,rendering.and..not.marks_only.and.s%display%geometry.and.allocated(s%tool%grid%points))))
        if(size(objects)>n)then
            associate(object=>objects(n+1),grid=>s%tool%grid)
                object%variant=0
                object%kind=s%tool%kind
                object%counts=grid%counts
                call project_points(s,camera,object%points,grid%points)
                point_count=size(object%points,2,kind=int64)
                object%selected=.false.
                object%selection_marked=.false.
                object%group_member=.false.
                object%is_point=object%kind==1.and.size(grid%points,2)==1
                object%material%rgb=[100,193,201]
                object%feature=0
                object%feature_number=0
                if(object%kind==3)call project_boundary(object)
            end associate
        end if
        if(n==0)then
            if(present(projected_points))projected_points=point_count
            return
        end if
        if(needs_marks.and.(mark_selection.or.preview_active).and..not.allocated(selection))call build_patch_selection(s,selection)
        threads=1
        if(rendering.and.n>=64)threads=viewport_thread_count(n,64)
        !$omp parallel do if(threads>1) num_threads(threads) schedule(guided) &
        !$omp default(none) shared(s,camera,objects,n,targets,selection,screen_spans,light,query,rendering,preview_active,spacing,edit_kind,edit_slots) &
        !$omp private(kind,variant,side,moving,refined,slot) reduction(+:point_count)
        do i=1,n
            kind=targets(1,i)
            variant=targets(2,i)
            associate(object=>objects(i),entry=>s%document%scene%catalog(kind)%entries(variant),display=>s%display_cache%ranks(kind))
                object%kind=kind
                object%variant=variant
                object%selected=s%selected_multipatch==0.and.s%live_scene%valid.and.s%live_scene%dimension==kind.and. &
                    s%live_scene%variant==variant
                object%selection_marked=.false.
                object%group_member=.false.
                if(allocated(selection))then
                    object%selection_marked=selection(variant,kind)%patch
                    object%group_member=selection(variant,kind)%member
                    object%selected_features=selection(variant,kind)%features
                end if
                object%counts=entry%patch%sample_counts
                object%is_point=kind==1.and.entry%patch%control_counts(1)==1
                call resolve_material(s%document%scene,kind,variant,object)
                object%feature=0
                object%feature_number=0
                if(object%selected.and.all(s%viewport_feature(:2)==[kind,variant]))then
                    object%feature=s%viewport_feature(3)
                    object%feature_number=s%viewport_feature(4)
                end if
                moving=preview_active.and.(object%selected.or.(s%selected_multipatch>0.and.object%group_member))
                object%moving=moving
                refined=rendering.and..not.light.and.display_grid_current(s,kind,variant)
                if(kind==edit_kind)then
                    slot=edit_slots(variant)
                    if(slot/=0)then
                        call project_edited_patch(s,camera,slot,object)
                        point_count=point_count+size(object%points,2,kind=int64)
                        cycle
                    end if
                end if
                if(refined.and.kind<3)then
                    object%counts=display%entries(variant)%counts
                    call project_points(s,camera,object%points,display%entries(variant)%grids(1)%points,moving)
                else if(rendering.and..not.moving.and..not.refined.and.kind>1)then
                    object%source_counts=entry%patch%sample_counts
                    object%counts=display_grid_counts(entry%patch%points,object%counts,screen_spans(i),spacing)
                    call project_display_grid(s,camera,object%points,entry%patch%points,entry%patch%sample_counts,object%counts)
                else if(query)then
                    call project_query_patch(s,camera,object,entry%patch%points)
                else
                    call project_points(s,camera,object%points,entry%patch%points,moving)
                end if
                point_count=point_count+size(object%points,2,kind=int64)
                if(kind/=3)cycle
                if(refined)then
                    call reserve_boundary(object,display%entries(variant)%counts)
                    do side=1,6
                        call project_into(s,camera,object%boundary(:,object%offset(side-1)+1:object%offset(side)), &
                            display%entries(variant)%grids(side)%points,moving)
                    end do
                    point_count=point_count+size(object%boundary,2,kind=int64)
                else
                    call project_boundary(object)
                end if
            end associate
        end do
        !$omp end parallel do
        if(present(projected_points))projected_points=point_count
    end subroutine project_scene

    ! Resolve overlapping cursor candidates on a stable parameter grid. Reducing
    ! straight directions changes depth tie breaks at coincident patch corners.
    ! Only resample candidates under the pointer, never the whole visible scene.
    subroutine project_query_patch(s,camera,object,base)
        type(studio_t),intent(in) :: s
        type(camera_t),intent(in) :: camera
        type(projected_patch),intent(inout) :: object
        real(dp),intent(in) :: base(:,:)
        integer :: counts(3),resolution(3)
        class(*),allocatable :: geometry
        real(rk),allocatable :: points(:,:)

        resolution=s%document%patches%patch_resolution(object%kind,object%variant)
        counts=reference_grid_counts(object%kind,resolution)
        if(any(counts/=object%counts))then
            call s%document%patches%copy_geometry(object%kind,object%variant,geometry)
            if(allocated(geometry))then
                if(sample_patch_geometry(geometry,counts,points))then
                    object%counts=counts
                    call project_points(s,camera,object%points,transpose(real(points,dp)))
                    return
                end if
            end if
        end if
        call project_points(s,camera,object%points,base)
    end subroutine

    subroutine project_edited_patch(s,camera,slot,object)
        type(studio_t),intent(in) :: s
        type(camera_t),intent(in) :: camera
        integer,intent(in) :: slot
        type(projected_patch),intent(inout) :: object

        if(slot<0)then
            object%counts=s%knot_drag_grid%counts
            call project_points(s,camera,object%points,s%knot_drag_grid%points)
        else if(allocated(s%deformation%draft))then
            associate(d=>s%deformation%draft)
                object%counts=d%resolution
                call project_points(s,camera,object%points,transpose(d%members(slot)%wire))
            end associate
        else
            associate(grid=>s%control_dependency_source%grids(slot))
                object%counts=grid%counts
                call project_points(s,camera,object%points,grid%points)
            end associate
        end if
        if(object%kind==3)call project_boundary(object)
    end subroutine

    subroutine build_patch_selection(s,selection)
        type(studio_t),intent(in) :: s
        type(patch_display_selection),allocatable,intent(out) :: selection(:,:)
        integer :: rank,maximum,i

        maximum=0
        do rank=1,size(s%document%scene%catalog)
            if(allocated(s%document%scene%catalog(rank)%entries))then
                maximum=max(maximum,size(s%document%scene%catalog(rank)%entries))
            end if
        end do
        allocate(selection(maximum,3))
        if(.not.s%selection%is_set())then
            call add_group(s%selected_multipatch)
            if(s%selected_multipatch/=0.or.s%selected_mesh/=0.or..not.s%live_scene%valid)return
            rank=s%live_scene%dimension
            i=s%live_scene%variant
            if(i>=1.and.i<=maximum.and.rank>=1.and.rank<=3)selection(i,rank)%patch=.true.
            return
        end if
        do i=1,s%selection%count()
            associate(target=>s%selection%at(i))
                select case(target%category)
                case(selection_assembly)
                    call add_group(target%id)
                case(selection_patch,selection_control)
                    if(target%id<1.or.target%id>maximum.or.target%rank<1.or.target%rank>3)cycle
                    associate(entry=>selection(target%id,target%rank))
                        entry%patch=.true.
                        if(target%category/=selection_patch)cycle
                        if(target%feature<pick_face.or.target%feature>pick_vertex)cycle
                        if(target%item<1.or.target%item>bit_size(0))cycle
                        entry%features(target%feature)=ibset(entry%features(target%feature),target%item-1)
                    end associate
                case default
                    continue
                end select
            end associate
        end do
    contains
        subroutine add_group(id)
            integer,intent(in) :: id
            integer :: j,member

            if(id<1.or.id>count_multipatches(s%document%multipatches))return
            associate(group=>s%document%multipatches%groups(id)%definition)
                do j=1,size(group%members)
                    member=group%members(j)
                    if(member<1.or.member>maximum)cycle
                    selection(member,group%kind)%member=.true.
                end do
            end associate
        end subroutine add_group
    end subroutine build_patch_selection

    function viewport_patch_target(s,kind,variant) result(target)
        type(studio_t),intent(in) :: s
        integer,intent(in) :: kind,variant
        type(selection_target_t) :: target
        integer :: group,owner

        if(kind<1.or.variant<1)return
        target=selection_target_t(selection_patch,variant,kind)
        if(s%feature_pick_mode/=pick_multipatch)return
        owner=0
        do group=1,count_multipatches(s%document%multipatches)
            if(.not.multipatch_contains(s%document%multipatches,group,kind,variant))cycle
            if(owner>0)return
            owner=group
        end do
        if(owner>0)target=selection_target_t(selection_assembly,owner)
    end function viewport_patch_target

    logical function multipatch_control_scope(s) result(active)
        type(studio_t),intent(in) :: s

        active=.false.
        if(s%selected_multipatch<1.or.s%selected_multipatch>count_multipatches(s%document%multipatches))return
        active=.true.
        if(.not.s%selection%is_set())return
        active=s%selection%count()==1.and.s%selection%contains(selection_target_t(selection_assembly,s%selected_multipatch))
    end function multipatch_control_scope

    logical function shared_control_position(s,point,position) result(available)
        type(studio_t),intent(in) :: s
        integer,intent(in) :: point
        real(dp),intent(out) :: position(3)

        available=.false.
        position=0.0_dp
        if(.not.multipatch_control_scope(s).or..not.s%shared_controls%valid)return
        if(point<1.or.point>size(s%shared_controls%points,2))return
        position=s%shared_controls%points(:,point)
        available=.true.
    end function shared_control_position

    logical function viewport_control_position(s,point,position) result(available)
        type(studio_t),intent(in) :: s
        integer,intent(in) :: point
        real(dp),intent(out) :: position(3)

        if(multipatch_control_scope(s))then
            available=shared_control_position(s,point,position)
            return
        end if
        available=.false.
        position=0.0_dp
        if(.not.has_controls(s))return
        if(point<1.or.point>size(s%live_scene%controls,2))return
        position=s%live_scene%controls(:,point)
        available=.true.
    end function viewport_control_position

    logical function selected_controls_available(s) result(available)
        type(studio_t),intent(in) :: s
        type(patch_display_selection),allocatable :: selection(:,:)
        integer :: kind,id

        available=.false.
        if(.not.s%display%geometry)return
        call build_patch_selection(s,selection)
        do kind=1,size(s%document%scene%catalog)
            if(.not.allocated(s%document%scene%catalog(kind)%entries))cycle
            do id=1,size(s%document%scene%catalog(kind)%entries)
                if(.not.(selection(id,kind)%patch.or.selection(id,kind)%member))cycle
                if(.not.scene_patch_drawn(s,kind,id))cycle
                if(.not.valid_controls(s%document%scene%catalog(kind)%entries(id)%patch))cycle
                available=.true.
                return
            end do
        end do
    end function selected_controls_available

    subroutine project_selected_controls(s,camera,clip,patches,preview,mesh_coverage)
        type(studio_t),intent(in) :: s
        type(camera_t),intent(in) :: camera
        real(dp),intent(in) :: clip(4)
        type(projected_control_patch),allocatable,intent(inout) :: patches(:)
        logical,intent(in),optional :: preview
        logical,intent(in),optional :: mesh_coverage(:,:)
        type(patch_display_selection),allocatable :: selection(:,:)
        integer,allocatable :: targets(:,:)
        logical,allocatable :: coverage(:,:)
        logical,allocatable :: moved(:)
        integer,allocatable :: dependency_rows(:)
        integer :: kind,id,n,i,member,first,last,j,point
        logical :: moving,focused,with_preview,shared
        real(dp) :: displacement(3)

        if(allocated(patches))deallocate(patches)
        if(.not.s%display%geometry.or..not.any(s%layers(3:4)))then
            allocate(patches(0))
            return
        end if
        with_preview=.false.
        if(present(preview))with_preview=preview
        shared=multipatch_control_scope(s).and.s%shared_controls%valid
        if(shared.and.present(preview))call shared_control_preview(s,moved,displacement)
        if(present(preview))call control_dependency_rows(s,dependency_rows)
        if(s%section%mode>0.and..not.present(mesh_coverage))call mesh_covered_patches(s,coverage)
        call build_patch_selection(s,selection)
        allocate(targets(2,count(selection%patch.or.selection%member)))
        n=0
        do kind=1,size(s%document%scene%catalog)
            if(.not.allocated(s%document%scene%catalog(kind)%entries))cycle
            do id=1,size(s%document%scene%catalog(kind)%entries)
                associate(mark=>selection(id,kind),patch=>s%document%scene%catalog(kind)%entries(id)%patch)
                    if(.not.(mark%patch.or.mark%member))cycle
                    if(.not.scene_patch_drawn(s,kind,id).or..not.valid_controls(patch))cycle
                    if(kind==3.and.s%section%mode>0)then
                        if(present(mesh_coverage))then
                            if(mesh_coverage(id,kind))cycle
                        else
                            if(coverage(id,kind))cycle
                        end if
                    end if
                    if(.not.(with_preview.or.s%control_dragging))then
                        if(.not.viewport_clip_intersects(project_viewport_box(camera, &
                            minval(patch%controls,dim=2),maxval(patch%controls,dim=2)),clip))cycle
                    end if
                    n=n+1
                    targets(:,n)=[kind,id]
                end associate
            end do
        end do
        allocate(patches(n))
        do i=1,n
            kind=targets(1,i)
            id=targets(2,i)
            associate(patch=>s%document%scene%catalog(kind)%entries(id)%patch,controls=>patches(i))
                focused=s%selected_multipatch==0.and.s%live_scene%valid.and. &
                    s%live_scene%dimension==kind.and.s%live_scene%variant==id
                moving=with_preview.and.(focused.or.(s%selected_multipatch>0.and.selection(id,kind)%member))
                controls%kind=kind
                controls%id=id
                controls%counts=patch%control_counts
                controls%focused=focused
                if(focused.and.has_controls(s))then
                    call project_points(s,camera,controls%points,s%live_scene%controls,moving)
                    controls%counts=s%live_scene%control_counts
                else
                    call project_points(s,camera,controls%points,patch%controls,moving)
                end if
                if(shared.and.selection(id,kind)%member)then
                    member=findloc(s%shared_controls%members,id,dim=1)
                    if(member>0)then
                        first=s%shared_controls%offsets(member)+1
                        last=s%shared_controls%offsets(member+1)
                        if(last-first+1==size(controls%points,2))controls%shared_ids=s%shared_controls%map(first:last)
                    end if
                end if
                if(.not.present(preview).or..not.s%control_dragging)cycle
                if(allocated(controls%shared_ids))then
                    if(allocated(dependency_rows))call project_patch_dependency_positions( &
                        s,camera,s%shared_controls,controls%shared_ids,patch%controls,dependency_rows,controls%points)
                    if(.not.allocated(moved))cycle
                    do j=1,size(controls%shared_ids)
                        if(.not.moved(controls%shared_ids(j)))cycle
                        if(controls%shared_ids(j)==s%selected_control)then
                            controls%points(:,j)=camera%project(s%control_preview)
                        else
                            controls%points(:,j)=camera%project(s%shared_controls%points(:,controls%shared_ids(j))+displacement)
                        end if
                    end do
                else if(focused)then
                    if(allocated(dependency_rows))then
                        associate(base=>s%control_dependency_source%member_controls)
                            if(base%valid)then
                                member=findloc(base%members,id,dim=1)
                                if(member>0)then
                                    first=base%offsets(member)+1
                                    last=base%offsets(member+1)
                                    if(last-first+1==size(controls%points,2))call project_patch_dependency_positions( &
                                        s,camera,base,base%map(first:last),s%live_scene%controls,dependency_rows,controls%points)
                                end if
                            end if
                        end associate
                    end if
                    if(allocated(s%control_drag%points))then
                        displacement=s%control_preview-s%control_drag%origin
                        do j=1,size(s%control_drag%points)
                            point=s%control_drag%points(j)
                            controls%points(:,point)=camera%project(s%live_scene%controls(:,point)+displacement)
                        end do
                    end if
                end if
            end associate
        end do
    end subroutine project_selected_controls

    subroutine project_shared_controls(s,camera,patches,points,visible,preview)
        type(studio_t),intent(in) :: s
        type(camera_t),intent(in) :: camera
        type(projected_control_patch),intent(in) :: patches(:)
        real(dp),allocatable,intent(out) :: points(:,:)
        logical,allocatable,intent(out) :: visible(:)
        logical,intent(in),optional :: preview
        logical,allocatable :: moved(:)
        real(dp) :: displacement(3)
        integer :: i,id

        if(.not.multipatch_control_scope(s).or..not.s%shared_controls%valid)then
            allocate(points(3,0),visible(0))
            return
        end if
        call visible_shared_controls(s,patches,visible)
        call project_points(s,camera,points,s%shared_controls%points,preview)
        if(.not.present(preview))return
        call shared_control_preview(s,moved,displacement)
        if(allocated(moved))then
            do i=1,size(visible)
                if(.not.(moved(i).and.visible(i)))cycle
                if(i==s%selected_control)then
                    points(:,i)=camera%project(s%control_preview)
                else
                    points(:,i)=camera%project(s%shared_controls%points(:,i)+displacement)
                end if
            end do
        end if
        if(.not.control_dependencies_available(s))return
        associate(dependent=>s%control_dependency_preview)
            do i=1,size(dependent%ids)
                id=dependent%ids(i)
                if(visible(id))points(:,id)=camera%project(dependent%points(:,i))
            end do
        end associate
    end subroutine project_shared_controls

    logical function control_dependencies_available(s) result(available)
        type(studio_t), intent(in) :: s

        available=.false.
        if(.not.s%control_dragging.or.s%control_dependency_source%assembly<=0)return
        if(.not.allocated(s%control_dependency_preview%ids))return
        available=size(s%control_dependency_preview%ids)>0
    end function control_dependencies_available

    subroutine control_dependency_rows(s,rows)
        type(studio_t), intent(in) :: s
        integer, allocatable, intent(out) :: rows(:)
        integer :: i,control_count

        if(.not.control_dependencies_available(s))return
        if(s%control_dependency_source%member_controls%valid)then
            control_count=size(s%control_dependency_source%member_controls%weights)
        else
            if(.not.s%shared_controls%valid)return
            control_count=size(s%shared_controls%weights)
        end if
        allocate(rows(control_count),source=0)
        do i=1,size(s%control_dependency_preview%ids)
            rows(s%control_dependency_preview%ids(i))=i
        end do
    end subroutine control_dependency_rows

    subroutine project_patch_dependency_positions(s,camera,base,ids,original,rows,projected)
        type(studio_t), intent(in) :: s
        type(camera_t), intent(in) :: camera
        type(multipatch_controls_t), intent(in) :: base
        integer, intent(in) :: ids(:),rows(:)
        real(dp), intent(in) :: original(:,:)
        real(dp), intent(inout) :: projected(:,:)
        integer :: i,id,row

        do i=1,size(ids)
            id=ids(i)
            row=rows(id)
            if(row==0)cycle
            if(.not.s%control_dependency_preview%moved(row))cycle
            projected(:,i)=camera%project(original(:,i)+(s%control_dependency_preview%points(:,row)-base%points(:,id)))
        end do
    end subroutine project_patch_dependency_positions

    subroutine project_control_dependencies(s,camera,shared_visible,mesh_coverage,points,visible)
        type(studio_t), intent(in) :: s
        type(camera_t), intent(in) :: camera
        logical, intent(in) :: shared_visible(:),mesh_coverage(:,:)
        real(dp), allocatable, intent(out) :: points(:,:)
        logical, allocatable, intent(out) :: visible(:)
        integer, allocatable :: rows(:)
        integer :: member,patch,rank,i,row

        if(.not.control_dependencies_available(s))then
            allocate(points(3,0),visible(0))
            return
        end if
        associate(dependent=>s%control_dependency_preview,base=>s%control_dependency_source%member_controls)
            allocate(visible(size(dependent%ids)),source=.false.)
            call project_points(s,camera,points,dependent%points)
            if(.not.base%valid)then
                if(size(shared_visible)>0)visible=shared_visible(dependent%ids)
                return
            end if
            call control_dependency_rows(s,rows)
            rank=base%kind
            do member=1,size(base%members)
                patch=base%members(member)
                if(.not.scene_patch_drawn(s,rank,patch))cycle
                if(rank==3.and.s%section%mode>0)then
                    if(mesh_coverage(patch,rank))cycle
                end if
                do i=base%offsets(member)+1,base%offsets(member+1)
                    row=rows(base%map(i))
                    if(row>0)visible(row)=.true.
                end do
            end do
        end associate
    end subroutine project_control_dependencies

    subroutine visible_shared_controls(s,patches,visible)
        type(studio_t),intent(in) :: s
        type(projected_control_patch),intent(in) :: patches(:)
        logical,allocatable,intent(out) :: visible(:)
        integer :: i,j

        allocate(visible(size(s%shared_controls%points,2)),source=.false.)
        do i=1,size(patches)
            if(.not.allocated(patches(i)%shared_ids))cycle
            do j=1,size(patches(i)%shared_ids)
                visible(patches(i)%shared_ids(j))=.true.
            end do
        end do
    end subroutine visible_shared_controls

    subroutine shared_control_preview(s,moved,displacement)
        type(studio_t),intent(in) :: s
        logical,allocatable,intent(out) :: moved(:)
        real(dp),intent(out) :: displacement(3)
        integer :: i,point

        displacement=0.0_dp
        if(.not.s%control_dragging)return
        if(.not.shared_control_position(s,s%selected_control,displacement))return
        displacement=s%control_preview-displacement
        allocate(moved(size(s%shared_controls%points,2)),source=.false.)
        moved(s%selected_control)=.true.
        if(.not.allocated(s%selected_shared_controls))return
        if(.not.any(s%selected_shared_controls==s%selected_control))return
        do i=1,size(s%selected_shared_controls)
            point=s%selected_shared_controls(i)
            if(point>=1.and.point<=size(moved))moved(point)=.true.
        end do
    end subroutine shared_control_preview

    pure function display_grid_counts(points,counts,span,spacing) result(samples)
        real(dp),intent(in) :: points(:,:)
        integer,intent(in) :: counts(3)
        real(dp),intent(in) :: span,spacing
        integer :: samples(3),stride(3),middle(3),node,first,last,axis
        real(dp) :: tolerance

        samples=counts
        if(span/real(max(1,maxval(counts)-1),dp)>=spacing)return
        if(span>=0.0_dp)samples=min(counts,max(2,ceiling(span/spacing)+1))
        if(all(samples==counts))return
        stride=[1,counts(1),product(counts(:2))]
        middle=(counts-1)/2
        node=1+dot_product(middle,stride)
        do axis=1,3
            if(samples(axis)==counts(axis).or.samples(axis)>=5)cycle
            first=node-middle(axis)*stride(axis)
            last=first+(counts(axis)-1)*stride(axis)
            tolerance=32.0_dp*epsilon(1.0_dp)*max(1.0_dp,maxval(abs(points(:,first))),maxval(abs(points(:,last))))
            if(norm2(points(:,first)-points(:,last))<=tolerance)samples(axis)=min(5,counts(axis))
        end do
    end function display_grid_counts

    subroutine project_display_grid(s,camera,projected,points,counts,samples)
        type(studio_t),intent(in) :: s
        type(camera_t),intent(in) :: camera
        real(dp),intent(in) :: points(:,:)
        integer,intent(in) :: counts(3),samples(3)
        real(dp),allocatable,intent(out) :: projected(:,:)
        integer,parameter :: block_size=128
        integer :: i,j,k,index,node,first,n,base
        real(dp) :: step(3),block(3,block_size)

        if(all(counts==samples))then
            call project_points(s,camera,projected,points)
            return
        end if
        allocate(projected(3,product(samples)))
        step=real(counts-1,dp)/real(max(1,samples-1),dp)
        index=0
        do k=0,samples(3)-1
            do j=0,samples(2)-1
                ! Keep the exact sampled indices and use the same centered projector
                ! as a full grid. Each worker needs only a small, contiguous block.
                base=1+counts(1)*(nint(j*step(2))+counts(2)*nint(k*step(3)))
                do first=0,samples(1)-1,block_size
                    n=min(block_size,samples(1)-first)
                    do i=1,n
                        node=base+nint((first+i-1)*step(1))
                        block(:,i)=points(:,node)
                    end do
                    call camera%project_points(block(:,:n),projected(:,index+1:index+n))
                    index=index+n
                end do
            end do
        end do
    end subroutine project_display_grid

    ! Resolve links once, before parallel raster bands. Most patches need no face storage.
    pure subroutine resolve_material(scene,kind,variant,object)
        type(studio_scene_t),intent(in) :: scene
        integer,intent(in) :: kind,variant
        type(projected_patch),intent(inout) :: object
        integer :: side

        object%material=effective_material(scene,kind,variant)
        object%opaque=object%material%opacity==255
        if(kind/=3)return
        associate(ids=>scene%catalog(kind)%entries(variant)%face_ids)
            if(all(ids==0))return
            allocate(object%faces(6),source=object%material)
            do side=1,6
                if(ids(side)>0)object%faces(side)=effective_material(scene,kind,variant,side)
            end do
            object%opaque=all(object%faces%opacity==255)
        end associate
    end subroutine resolve_material

    pure integer function face_opacity(object,side) result(opacity)
        type(projected_patch),intent(in) :: object
        integer,intent(in) :: side

        opacity=object%material%opacity
        if(allocated(object%faces))opacity=object%faces(side)%opacity
    end function face_opacity

    pure subroutine projected_face_axes(object,side,axes,counts)
        type(projected_patch),intent(in) :: object
        integer,intent(in) :: side
        integer,intent(out) :: axes(2),counts(2)
        integer :: axis

        if(object%kind==3)then
            axis=(side+1)/2
            axes=[mod(axis,3)+1,mod(axis+1,3)+1]
            counts=object%boundary_counts(axes)
        else
            axes=[1,2]
            counts=object%counts(:2)
        end if
    end subroutine projected_face_axes

    pure subroutine reserve_boundary(object,counts)
        type(projected_patch),intent(inout) :: object
        integer,intent(in) :: counts(3)
        integer :: side,axes(2),face_counts(2)

        object%boundary_counts=counts
        object%offset(0)=0
        do side=1,6
            call projected_face_axes(object,side,axes,face_counts)
            object%offset(side)=object%offset(side-1)+product(int(face_counts,int64))
        end do
        allocate(object%boundary(3,object%offset(6)))
    end subroutine reserve_boundary

    pure subroutine project_boundary(object)
        type(projected_patch),intent(inout) :: object
        integer :: axes(2),counts(2),axis,stride(3),base,i,j,node,side,volume_counts(3)
        integer(int64) :: row

        volume_counts=object%counts
        call reserve_boundary(object,volume_counts)
        stride=[1,volume_counts(1),product(volume_counts(:2))]
        do side=1,6
            axis=(side+1)/2
            call projected_face_axes(object,side,axes,counts)
            base=1+mod(side+1,2)*(volume_counts(axis)-1)*stride(axis)
            row=object%offset(side-1)
            do j=0,counts(2)-1
                do i=0,counts(1)-1
                    row=row+1
                    node=base+i*stride(axes(1))+j*stride(axes(2))
                    object%boundary(:,row)=object%points(:,node)
                end do
            end do
        end do
    end subroutine project_boundary

    pure subroutine projected_edge_range(object,edge,sides,first,last,stride)
        type(projected_patch),intent(in) :: object
        integer,intent(in) :: edge
        integer,intent(out) :: sides(2),stride
        integer(int64),intent(out) :: first,last
        integer :: fixed,side,axes(2),counts(2)

        sides=patch_edge_boundaries(object%kind,edge)
        first=1
        last=0
        stride=1
        if(edge<1.or.edge>edge_total(object%kind))return
        if(object%kind==1)then
            last=object%counts(1)
            return
        end if
        call projected_face_axes(object,sides(1),axes,counts)
        if(object%kind==3)first=first+object%offset(sides(1)-1)
        side=sides(object%kind-1)
        fixed=merge(1,2,axes(1)==(side+1)/2)
        if(mod(side,2)==0)first=first+(counts(fixed)-1)*merge(1,counts(1),fixed==1)
        if(fixed==1)stride=counts(1)
        last=first+(counts(3-fixed)-1)*stride
    end subroutine projected_edge_range

    function projected_edge(object,edge,sides) result(points)
        type(projected_patch),intent(in) :: object
        integer,intent(in) :: edge
        integer,intent(out) :: sides(2)
        real(dp),allocatable :: points(:,:)
        integer :: stride
        integer(int64) :: first,last

        call projected_edge_range(object,edge,sides,first,last,stride)
        if(object%kind==3.and.last>0)then
            points=object%boundary(:,first:last:stride)
        else
            points=object%points(:,first:last:stride)
        end if
    end function projected_edge

    logical function show_volume_slice(s) result(shown)
        type(studio_t),intent(in) :: s
        type(projected_patch) :: active

        shown=.false.
        if(s%selected_multipatch>0.or.s%live_scene%dimension/=3)return
        shown=s%layers(2).or..not.s%layers(1)
        if(shown)return
        if(.not.scene_has_entry(s%document%scene,3,s%live_scene%variant))return
        call resolve_material(s%document%scene,3,s%live_scene%variant,active)
        shown=.not.active%opaque
    end function show_volume_slice

    logical function active_patch_visible(s) result(visible)
        type(studio_t), intent(in) :: s

        visible=s%live_scene%valid.and.scene_patch_drawn(s,s%live_scene%dimension,s%live_scene%variant)
    end function active_patch_visible

    logical function has_controls(s) result(available)
        type(studio_t), intent(in) :: s

        available=valid_controls(s%live_scene)
    end function has_controls

    logical function valid_controls(patch) result(available)
        type(single_patch_scene),intent(in) :: patch

        available=.false.
        if(.not.allocated(patch%controls))return
        if(any(patch%control_counts<1))return
        available=size(patch%controls,1)==3.and.size(patch%controls,2)==product(patch%control_counts)
    end function valid_controls

    logical function has_slice(s,counts) result(available)
        type(studio_t), intent(in) :: s
        integer, intent(in) :: counts(3)
        available=.false.
        if (.not.allocated(s%live_slice)) return
        available=size(s%live_slice,1)==3.and.size(s%live_slice,2)==product(counts(s%slice_axes()))
    end function has_slice

    pure integer function corner_sample(counts,kind,corner) result(node)
        integer,intent(in) :: counts(3),kind,corner
        integer :: axis,stride(3)

        stride=[1,counts(1),product(counts(:2))]
        node=1
        do axis=1,kind
            if(btest(corner-1,axis-1))node=node+(counts(axis)-1)*stride(axis)
        end do
    end function corner_sample

    pure subroutine edge_samples(counts,kind,edge,nodes,n,sides)
        integer,intent(in) :: counts(3),kind,edge
        integer,intent(out) :: nodes(:),n,sides(2)
        integer :: base,i,axis,fixed,other,stride(3)

        n=0; sides=0
        if(edge<1.or.edge>edge_total(kind))return
        stride=[1,counts(1),product(counts(:2))]
        base=1; axis=1
        if(kind==2)then
            fixed=(edge+1)/2
            axis=3-fixed
            sides=patch_edge_boundaries(kind,edge)
            if(mod(edge,2)==0)base=base+(counts(fixed)-1)*stride(fixed)
        else if(kind==3)then
            axis=(edge+3)/4
            fixed=mod(axis,3)+1; other=mod(axis+1,3)+1
            sides=patch_edge_boundaries(kind,edge)
            if(mod(sides(1),2)==0)base=base+(counts(fixed)-1)*stride(fixed)
            if(mod(sides(2),2)==0)base=base+(counts(other)-1)*stride(other)
        end if
        n=counts(axis)
        nodes(:n)=[(base+i*stride(axis),i=0,n-1)]
    end subroutine edge_samples

    function viewport_feature_text(s) result(label)
        type(studio_t), intent(in) :: s
        character(:), allocatable :: label
        character(5), parameter :: bounds(6)=[character(5)::'U min','U max','V min','V max','W min','W max']
        integer :: kind,number,sides(2),dummy(2),n,axis

        label=''
        if(s%selected_multipatch>0.or..not.s%live_scene%valid)return
        kind=s%viewport_feature(1); number=s%viewport_feature(4)
        if(kind/=s%live_scene%dimension.or.s%viewport_feature(2)/=s%live_scene%variant.or.number<1)return
        if(.not.active_patch_visible(s))return
        if(kind==1.and.s%live_scene%control_counts(1)==1)then
            label='Point'
            return
        end if
        select case(s%viewport_feature(3))
        case(pick_face)
            if(kind==2)label='Surface face'
            if(kind==3.and.number<=size(bounds))label='Face · '//bounds(number)
        case(pick_edge)
            if(kind==1)label='Curve edge'
            if(kind==2.and.number<=4)label='Edge · '//bounds(number)
            if(kind==3.and.number<=12)then
                call edge_samples([2,2,2],kind,number,dummy,n,sides)
                label='Edge · '//bounds(sides(1))//' / '//bounds(sides(2))
            end if
        case(pick_vertex)
            label='Vertex'
            if(kind==1)label='Endpoint'
            do axis=1,kind
                if(axis==1)then
                    label=label//' · '
                else
                    label=label//' / '
                end if
                label=label//bounds(2*axis-1+ibits(number-1,axis-1,1))
            end do
        case default
            return
        end select
    end function viewport_feature_text

    integer function pick_control_point(s,x,y,view) result(point)
        type(studio_t), intent(in) :: s
        real(dp), intent(in) :: x,y
        type(camera_t), intent(out), optional :: view
        type(camera_t) :: camera
        real(dp) :: width,height,projected(3),distance,nearest,nearest_depth
        integer :: i

        point=0
        if(.not.s%display%geometry.or..not.s%layers(4).or..not.active_patch_visible(s).or..not.has_controls(s))return
        width=real(s%surface%width(),dp)
        height=real(s%surface%height(),dp)
        if(.not.in_drawable_view(width,height,x,y))return
        if(.not.prepare_camera(s,camera))return
        if(camera%scale<=0.0_dp)return
        if(present(view))view=camera

        nearest=s%options%value(opt_control)**2
        nearest_depth=-huge(1.0_dp)
        do i=1,size(s%live_scene%controls,2)
            projected=camera%project(s%live_scene%controls(:,i))
            if(.not.camera%is_visible(projected(3)))cycle
            if(.not.in_drawable_view(width,height,projected(1),projected(2)))cycle
            distance=(projected(1)-x)**2+(projected(2)-y)**2
            if(distance>nearest)cycle
            if(distance==nearest.and.projected(3)<=nearest_depth)cycle
            nearest=distance
            nearest_depth=projected(3)
            point=i
        end do
    end function pick_control_point

    subroutine pick_selected_control(s,x,y,kind,id,point)
        type(studio_t),intent(in) :: s
        real(dp),intent(in) :: x,y
        integer,intent(out) :: kind,id,point
        type(camera_t) :: camera
        type(projected_control_patch),allocatable :: patches(:)
        real(dp) :: width,height,distance,nearest,nearest_depth,projected(3)
        integer :: i,j
        logical :: focused

        kind=0; id=0; point=0
        if(.not.s%display%geometry.or..not.s%layers(4).or.multipatch_control_scope(s))return
        width=real(s%surface%width(),dp)
        height=real(s%surface%height(),dp)
        if(.not.in_drawable_view(width,height,x,y))return
        if(.not.prepare_camera(s,camera))return
        call project_selected_controls(s,camera,[x-s%options%value(opt_control),y-s%options%value(opt_control), &
            x+s%options%value(opt_control),y+s%options%value(opt_control)],patches)
        nearest=s%options%value(opt_control)**2
        nearest_depth=-huge(1.0_dp)
        focused=.false.
        do i=1,size(patches)
            associate(patch=>patches(i))
                do j=1,size(patch%points,2)
                    projected=patch%points(:,j)
                    if(.not.camera%is_visible(projected(3)))cycle
                    if(.not.in_drawable_view(width,height,projected(1),projected(2)))cycle
                    distance=(projected(1)-x)**2+(projected(2)-y)**2
                    if(distance>nearest)cycle
                    if(distance==nearest)then
                        if(projected(3)<nearest_depth)cycle
                        if(projected(3)==nearest_depth.and.(focused.or..not.patch%focused))cycle
                    end if
                    nearest=distance
                    nearest_depth=projected(3)
                    focused=patch%focused
                    kind=patch%kind; id=patch%id; point=j
                end do
            end associate
        end do
    end subroutine pick_selected_control

    integer function pick_shared_control(s,x,y) result(point)
        type(studio_t),intent(in) :: s
        real(dp),intent(in) :: x,y
        type(camera_t) :: camera
        type(projected_control_patch),allocatable :: patches(:)
        real(dp) :: projected(3)
        logical,allocatable :: visible(:)
        real(dp) :: width,height,nearest,depth,distance
        integer :: i

        point=0
        if(.not.s%display%geometry.or..not.s%layers(4).or..not.s%shared_controls%valid)return
        if(.not.multipatch_control_scope(s))return
        width=real(s%surface%width(),dp)
        height=real(s%surface%height(),dp)
        if(.not.in_drawable_view(width,height,x,y))return
        if(.not.prepare_camera(s,camera))return
        call project_selected_controls(s,camera,[x-s%options%value(opt_control),y-s%options%value(opt_control), &
            x+s%options%value(opt_control),y+s%options%value(opt_control)],patches)
        call visible_shared_controls(s,patches,visible)
        nearest=s%options%value(opt_control)**2
        depth=-huge(1.0_dp)
        do i=1,size(visible)
            if(.not.visible(i))cycle
            projected=camera%project(s%shared_controls%points(:,i))
            if(.not.camera%is_visible(projected(3)))cycle
            if(.not.in_drawable_view(width,height,projected(1),projected(2)))cycle
            distance=sum((projected(:2)-[x,y])**2)
            if(distance>nearest.or.(distance==nearest.and.projected(3)<=depth))cycle
            nearest=distance
            depth=projected(3)
            point=i
        end do
    end function pick_shared_control

    logical function begin_live_control_drag(s,x,y,control) result(hit)
        type(studio_t), intent(inout) :: s
        real(dp), intent(in) :: x,y
        integer,intent(in),optional :: control
        type(camera_t) :: camera
        real(dp) :: origin(3)

        hit=.false.
        if(.not.s%display%geometry)return
        s%control_dragging=.false.
        s%control_fields%editing=.false.
        s%control_snapped=.false.
        call clear_control_dependency_preview(s)
        if(multipatch_control_scope(s))then
            if(.not.s%layers(4))return
            if(present(control))then
                s%selected_control=control
            else
                s%selected_control=pick_shared_control(s,x,y)
            end if
            if(.not.prepare_camera(s,camera))return
        else if(present(control))then
            if(.not.active_patch_visible(s).or..not.has_controls(s).or..not.s%layers(4))return
            if(control<1.or.control>size(s%live_scene%controls,2))return
            if(.not.prepare_camera(s,camera))return
            s%selected_control=control
        else
            s%selected_control=pick_control_point(s,x,y,camera)
        end if
        if(.not.viewport_control_position(s,s%selected_control,origin))return
        s%control_preview=origin

        associate(drag=>s%control_drag)
            drag%frame=s%document%frames%current()
            drag%frame_name=s%document%frames%name_at(s%document%frames%active)
            drag%origin=origin
            drag%constraint=s%control_constraint
            drag%free_axes=control_free_axes(:,drag%constraint)
            drag%grid_plane=s%grid_plane
            drag%grid_spacing=s%grid_spacing
            drag%snap_target=s%snap_target
            drag%camera=camera
            drag%last_pointer=[x,y]
            drag%projection_visible=.true.
            drag%point=s%selected_control
            drag%assembly=merge(s%selected_multipatch,0,multipatch_control_scope(s))
            drag%kind=s%entity_kind
            drag%patch=s%live_scene%variant
            drag%points=drag_selection(s)
            drag%stamps=geometry_stamps(s)
            drag%snap_rejected=.false.
        end associate
        s%last_x=x
        s%last_y=y
        s%control_dragging=.true.
        call begin_control_dependency_preview(s)
        hit=.true.
    end function begin_live_control_drag

    function geometry_stamps(s) result(stamps)
        type(studio_t),intent(in) :: s
        integer(int64) :: stamps(3)
        stamps=[s%document%document_revision,s%document%patches%undo_stamp(), &
            multipatch_undo_stamp(s%document%multipatches,s%document%patches)]
    end function

    function drag_selection(s) result(points)
        type(studio_t),intent(in) :: s
        integer,allocatable :: points(:)
        if(multipatch_control_scope(s))then
            points=[s%selected_control]
            if(allocated(s%selected_shared_controls))then
                if(any(s%selected_shared_controls==s%selected_control))points=s%selected_shared_controls
            end if
        else
            points=selected_patch_controls(s,s%entity_kind,s%live_scene%variant,s%selected_control)
        end if
    end function

    logical function control_drag_matches(s) result(matches)
        type(studio_t),intent(in) :: s
        integer,allocatable :: points(:)
        matches=.false.
        associate(drag=>s%control_drag)
            if(s%selected_control/=drag%point.or..not.s%display%geometry)return
            if(merge(s%selected_multipatch,0,multipatch_control_scope(s))/=drag%assembly)return
            if(drag%assembly==0.and.(drag%patch/=s%live_scene%variant.or.drag%kind/=s%entity_kind))return
            if(any(geometry_stamps(s)/=drag%stamps))return
            points=drag_selection(s)
            if(size(points)/=size(drag%points))return
            matches=all(points==drag%points)
        end associate
    end function

    subroutine begin_control_dependency_preview(s)
        type(studio_t), intent(inout) :: s
        type(multipatch_controls_t) :: controls
        integer :: assembly,point

        associate(source=>s%control_dependency_source)
            if(multipatch_control_scope(s))then
                source%assembly=s%selected_multipatch
                source%point=s%selected_control
                return
            end if
            assembly=joined_patch_assembly(s%document,s%entity_kind,s%live_scene%variant)
            if(assembly==0)return
            call read_document_multipatch_controls(s%document,assembly,controls)
            if(.not.controls%valid)return
            point=assembly_control_id(controls,s%live_scene%variant,s%selected_control)
            if(point<1)return
            source%assembly=assembly
            source%point=point
            s%control_drag%member_points=assembly_control_ids(controls,s%live_scene%variant,s%control_drag%points)
            source%member_controls=controls
        end associate
    end subroutine begin_control_dependency_preview

    subroutine update_live_control_drag(s,x,y,temporary_snap,with_dependencies)
        type(studio_t), intent(inout) :: s
        real(dp), intent(in) :: x,y
        logical,intent(in),optional :: temporary_snap,with_dependencies
        real(dp) :: displacement(2),origin(3),offset(3),candidate(3)
        logical :: snap,show_dependencies,ok,axes(3)

        if(.not.s%control_dragging)return
        if(.not.viewport_control_position(s,s%selected_control,origin))return
        associate(drag=>s%control_drag)
            if(any(origin/=drag%origin))return
            drag%last_pointer=[x,y]
            drag%snap_rejected=.false.
            displacement=[x-s%last_x,y-s%last_y]
            s%control_preview=origin
            s%control_snapped=.false.
            if(norm2(displacement)>=control_drag_slop)then
                drag%projection_visible=screen_drag_offset(drag%camera,drag%frame,displacement,drag%constraint,offset,drag%origin)
                if(drag%projection_visible)then
                    call drag%frame%resolve_edit(origin,candidate,ok,offset=offset)
                    if(ok)s%control_preview=candidate
                    snap=s%snap_enabled
                    if(present(temporary_snap))snap=snap.or.temporary_snap
                    if(snap.and.ok)then
                        select case(drag%snap_target)
                        case(grid_snap)
                            axes=drag%free_axes
                            if(drag%constraint==0)axes(abs(plane_axes(3,drag%grid_plane)))=.false.
                            call drag%frame%grid_point(s%control_preview,drag%grid_spacing,candidate,ok,axes)
                            if(ok)then
                                s%control_snapped=accept_snap(s,candidate)
                                if(s%control_snapped)s%control_preview=candidate
                            end if
                        case(closest_snap)
                            call snap_native_closest(s)
                        case default
                            call snap_native_corner(s,origin)
                        end select
                    end if
                end if
            end if
        end associate
        show_dependencies=.true.
        if(present(with_dependencies))show_dependencies=with_dependencies
        if(show_dependencies)call update_control_dependency_preview(s,origin)
        call s%surface%update()
    end subroutine update_live_control_drag

    subroutine update_control_dependency_preview(s,origin,weight)
        use fordebug, only: debug
        type(debug) :: diagnostic
        type(studio_t), intent(inout) :: s
        real(dp), intent(in) :: origin(3)
        real(dp),optional,intent(in) :: weight
        type(multipatch_controls_t) :: edited

        type(studio_native_patch),allocatable :: candidates(:)
        type(single_patch_controls) :: controls
        integer,allocatable :: ids(:)
        type(live_patch_grid),allocatable :: grids(:)
        real(rk),allocatable :: xyz(:,:)
        integer :: i,kind
        kind=s%control_drag%kind
        associate(source=>s%control_dependency_source)
            if(all(s%control_preview==origin).and..not.present(weight))then
                if(allocated(source%grids))deallocate(source%grids)
                source%attempted=.false.
                source%error=''
                s%control_dependency_preview=multipatch_control_preview_t()
                return
            end if
            if(source%attempted.and.all(source%position==s%control_preview).and..not.present(weight))return
            if(present(weight))then
                if(allocated(source%grids))deallocate(source%grids)
                if(allocated(source%basis_patch%geometry))then
                    deallocate(source%basis_patch%geometry)
                    if(s%basis%isVisible())call s%basis%update()
                end if
            end if
            source%attempted=.true.
            source%position=s%control_preview
            if(source%assembly==0)then
                call s%document%patches%read_controls(kind,controls,variant=s%control_drag%patch)
                if(.not.controls%valid)return
                call set_control_displacement(controls%points,s%selected_control,s%control_preview,s%control_drag%points)
                if(present(weight))controls%weights(s%selected_control)=weight
                ids=[s%control_drag%patch]
                allocate(candidates(1))
                call s%document%patches%copy_geometry(kind,ids(1),candidates(1)%geometry)
                if(.not.allocated(candidates(1)%geometry))return
                if(.not.replace_native_controls(candidates(1)%geometry,transpose(real(controls%points,rk)), &
                    real(controls%weights,rk),.true.,present(weight),diagnostic))then
                    source%error=trim(diagnostic%get_message())
                    return
                end if
                source%error=''
            else if(source%member_controls%valid)then
                edited=source%member_controls
                call set_multipatch_control_displacement(edited,source%point,s%control_preview,s%control_drag%member_points)
                if(present(weight))edited%weights(source%point)=weight
                call preview_document_multipatch_controls(s%document,source%assembly,edited,s%control_dependency_preview, &
                    source%error,interactive=.true.,baseline=source%member_controls,affected=ids,geometry=candidates)
            else
                edited=s%shared_controls
                call set_multipatch_control_displacement(edited,source%point,s%control_preview,s%selected_shared_controls)
                if(present(weight))edited%weights(source%point)=weight
                call preview_document_multipatch_controls(s%document,source%assembly,edited,s%control_dependency_preview, &
                    source%error,interactive=.true.,baseline=s%shared_controls,affected=ids,geometry=candidates)
            end if
            if(len(source%error)>0)then
                s%control_dependency_preview=multipatch_control_preview_t()
                return
            end if
            if(.not.allocated(ids))return
            allocate(grids(size(ids)))
            do i=1,size(ids)
                associate(grid=>grids(i))
                    grid%id=ids(i)
                    grid%counts=s%document%scene%catalog(kind)%entries(ids(i))%patch%sample_counts
                    if(.not.sample_patch_geometry(candidates(i)%geometry,grid%counts,xyz))return
                    allocate(grid%points(3,size(xyz,1)),source=0.0_dp)
                    grid%points(:size(xyz,2),:)=transpose(xyz)
                end associate
            end do
            if(present(weight))then
                i=findloc(ids,s%live_scene%variant,dim=1)
                if(i>0)then
                    call move_alloc(candidates(i)%geometry,source%basis_patch%geometry)
                    source%basis_member=ids(i)
                    source%basis_axis=0
                    if(s%basis%isVisible())call s%basis%update()
                end if
            end if
            call move_alloc(grids,source%grids)
        end associate
    end subroutine update_control_dependency_preview

    logical function accept_snap(s,target) result(accepted)
        type(studio_t),intent(in) :: s
        real(dp),intent(in) :: target(3)
        associate(drag=>s%control_drag)
            accepted=drag%frame%accepts_displacement(target-drag%origin,drag%free_axes,control_snap_tolerance(drag%origin,target))
        end associate
    end function

    subroutine snap_native_corner(s,start)
        type(studio_t), intent(inout) :: s
        real(dp),intent(in) :: start(3)
        type(camera_t) :: camera
        real(dp) :: nearest,depth,distance,width,height,candidate(3),screen(3),target(3),snapped(3)
        integer :: kind,variant,corner,node
        type(patch_projection) :: native
        character(:),allocatable :: error
        real(dp) :: clip(4)

        width=real(s%surface%width(),dp); height=real(s%surface%height(),dp)
        if(.not.prepare_camera(s,camera))return
        target=camera%project(s%control_preview)
        if(.not.camera%is_visible(target(3)))return
        clip=cursor_clip(s,target(1),target(2))
        nearest=s%options%value(opt_snap)**2; depth=-huge(1.0_dp)
        do kind=1,size(s%document%scene%catalog)
            if(.not.allocated(s%document%scene%catalog(kind)%entries))cycle
            do variant=1,size(s%document%scene%catalog(kind)%entries)
                associate(entry=>s%document%scene%catalog(kind)%entries(variant))
                    if(.not.scene_patch_drawn(s,kind,variant))cycle
                    if(.not.viewport_clip_intersects(project_viewport_box(camera,entry%patch%world_bounds(:,1), &
                        entry%patch%world_bounds(:,2)),clip))cycle
                    do corner=1,2**kind
                        node=corner_sample(entry%patch%sample_counts,kind,corner)
                        candidate=entry%patch%points(:,node)
                        screen=camera%project(candidate)
                        if(.not.camera%is_visible(screen(3)))cycle
                        if(sum((screen(:2)-target(:2))**2)>s%options%value(opt_snap)**2)cycle
                        call s%document%patches%project(kind,variant,0,s%control_preview,native,error,vertex=corner)
                        if(len(error)>0)cycle
                        candidate=native%position
                        if(.not.accept_snap(s,candidate))then
                            s%control_drag%snap_rejected=.true.
                            cycle
                        end if
                        if(all(candidate==start))then
                            if(kind==s%entity_kind.and.variant==s%live_scene%variant)cycle
                            if(multipatch_contains(s%document%multipatches,s%selected_multipatch,kind,variant))cycle
                        end if
                        screen=camera%project(candidate)
                        if(.not.camera%is_visible(screen(3)))cycle
                        if(.not.in_drawable_view(width,height,screen(1),screen(2)))cycle
                        distance=sum((screen(:2)-target(:2))**2)
                        if(distance>nearest.or.(distance==nearest.and.screen(3)<depth))cycle
                        nearest=distance; depth=screen(3); snapped=candidate
                        s%control_snapped=.true.
                    end do
                end associate
            end do
        end do
        if(s%control_snapped)s%control_preview=snapped
    end subroutine snap_native_corner

    subroutine snap_native_closest(s)
        type(studio_t), intent(inout) :: s
        type(camera_t) :: camera
        type(projected_patch), allocatable :: objects(:)
        type(patch_projection) :: native
        character(:),allocatable :: error
        real(dp) :: position(3),target(3),query(3),candidate(3),screen(3),normalized(3)
        real(dp) :: depth,distance,nearest,nearest_depth
        integer :: i,kind,variant,face
        logical :: hit

        if (.not.prepare_camera(s,camera))return
        position=s%control_preview
        target=camera%project(position)
        if(.not.camera%is_visible(target(3)))return
        if (.not.workspace_view_hit(s,target(1),target(2)))return
        call project_scene(s,camera,objects,clip=cursor_clip(s,target(1),target(2)),highlights=.false.,snap_targets=.true.)
        nearest=s%options%value(opt_snap)**2
        nearest_depth=-huge(1.0_dp)
        do i=1,size(objects)
            associate(object=>objects(i))
                if(object%selected)cycle
                if(.not.allocated(object%faces).and.object%material%opacity==0)cycle
                kind=object%kind
                variant=object%variant
                if(multipatch_contains(s%document%multipatches,s%selected_multipatch,kind,variant))cycle
                normalized=0.0_dp
                face=0
                if(kind==1)then
                    call nearest_curve_parameter(camera,object%points,target(:2),normalized(1),hit,distance,depth)
                else
                    call nearest_patch_face(camera,object,target(:2),hit,distance,depth,face,normalized,minimum_opacity=1,snap_radius=s%options%value(opt_snap))
                end if
                if(.not.hit.or.distance>s%options%value(opt_snap)**2)cycle
                ! Locate the cursor at the rendered target's depth before exact native projection.
                query=camera%unproject([target(:2),depth])
                if(kind/=3)face=0
                call s%document%patches%project(kind,variant,face,query,native,error,normalized=normalized)
                if(len(error)>0)cycle
                candidate=native%position
                screen=camera%project(candidate)
                if(.not.camera%is_visible(screen(3)))cycle
                if (.not.workspace_view_hit(s,screen(1),screen(2)))cycle
                distance=sum((screen(:2)-target(:2))**2)
                if(distance>s%options%value(opt_snap)**2)cycle
                if(.not.accept_snap(s,candidate))then
                    s%control_drag%snap_rejected=.true.
                    cycle
                end if
                if(s%control_snapped)then
                    ! Within a quarter square pixel, favor the visible front target.
                    if(distance>nearest+0.25_dp)cycle
                    if(abs(distance-nearest)<=0.25_dp.and.screen(3)<=nearest_depth)cycle
                end if
                nearest=distance
                nearest_depth=screen(3)
                s%control_preview=candidate
                s%control_snapped=.true.
            end associate
        end do
    end subroutine snap_native_closest

    ! Read the same immutable visibility snapshot used for exact picks. Never
    ! build an index, wait for a worker or accept a stale document here.
    function cad_pick_state(s) result(state)
        type(studio_t),intent(in) :: s
        character(11) :: state

        state='off'
        if(.not.s%options%nurbs())return
        state='inactive'
        if(.not.s%display%geometry.or.s%viewport_style==viewport_wireframe)return
        state='pending'
        if(.not.allocated(s%display_cache%lights).or.associated(s%display_cache%rays))return
        if(s%surface%boolProperty('studioSceneNeedsPaint'))return
        associate(lights=>s%display_cache%lights)
            if(allocated(lights%visibility_warning))then
                state='unavailable'
            else if(allocated(lights%shadows))then
                call inspect(lights%shadows)
            else if(allocated(lights%output))then
                if(.not.associated(lights%output%sampler%work))return
                if(allocated(lights%output%sampler%work%shadows))call inspect(lights%output%sampler%work%shadows)
            end if
        end associate
    contains
        subroutine inspect(cache)
            type(viewport_shadow_cache),intent(in) :: cache
            if(cache%sources%document/=s%document%document_revision)return
            if(cache%sources%stamp/=document_undo_stamp(s%document))return
            if(allocated(cache%error))then
                state='unavailable'
            else if(cache%sources%direct.and..not.allocated(cache%pending))then
                state='ready'
            end if
        end subroutine inspect
    end function cad_pick_state

    ! The same pinhole sample as Trace, in logical canvas coordinates. Query
    ! CAD independently of the raster grid. Mesh picking still owns its cell IDs.
    subroutine intersect_cad(s,camera,xy,result,opaque_only)
        use forcad_studio_materials, only: studio_material
        type(studio_t),intent(in) :: s
        type(camera_t),intent(in) :: camera
        real(dp),intent(in) :: xy(2)
        type(ray_hit),intent(out) :: result
        logical,intent(in) :: opaque_only

        ! Never substitute a sampled miss or a stale hit for an unfinished scene.
        result%unresolved=.true.
        if(cad_pick_state(s)/='ready')return
        associate(lights=>s%display_cache%lights)
            if(allocated(lights%shadows))then
                call query(lights%shadows)
            else
                call query(lights%output%sampler%work%shadows)
            end if
        end associate
    contains
        subroutine query(cache)
            type(viewport_shadow_cache),intent(in) :: cache
            type(studio_material) :: finish
            type(surface_workspace) :: scratch
            logical :: ready
            real(dp) :: start

            call cache%index%reserve(scratch,ready)
            if(.not.ready)return
            start=0
            do
                call cache%index%pick(camera,xy,result,after=start,work=scratch)
                if(result%kind==0.or.result%unresolved)return
                if(.not.scene_patch_drawn(s,result%kind,result%object).or.result%distance<=start)then
                    result=ray_hit(unresolved=.true.)
                    return
                end if
                if(.not.opaque_only)return
                finish=effective_material(s%document%scene,result%kind,result%object,result%face)
                if(finish%opacity==255)return
                start=result%distance
            end do
        end subroutine
    end subroutine

    subroutine pick_scene_patch(s,x,y,kind,variant,element,number,filter,details)
        type(studio_t), intent(in) :: s
        real(dp), intent(in) :: x,y
        integer, intent(out) :: kind,variant
        integer,intent(out),optional :: element,number
        integer,intent(in),optional :: filter
        type(ray_hit),intent(out),optional :: details
        type(ray_hit) :: exact
        type(camera_t) :: camera
        type(projected_patch), allocatable :: objects(:)
        real(dp) :: width,height,distance,depth,best_depth,best_distance,parameter,depth_limit,mesh_depth,depth_bias
        integer :: mesh,part,cell,face,mesh_owner,mesh_kind
        integer :: i,side,best,best_side,which,classification,mode,first,last
        logical :: hit,wants_feature,direct

        if(present(details))details=ray_hit()
        kind=0; variant=0
        if(present(element))element=0
        if(present(number))number=0
        if(.not.s%display%geometry)return
        wants_feature=present(element).or.present(number)
        mode=pick_automatic
        if(wants_feature.and.s%feature_pick_mode>=pick_face.and.s%feature_pick_mode<=pick_vertex)mode=s%feature_pick_mode
        if(present(filter))mode=filter
        width=real(s%surface%width(),dp)
        height=real(s%surface%height(),dp)
        if(.not.in_drawable_view(width,height,x,y))return
        if(.not.prepare_camera(s,camera))return
        direct=s%options%nurbs().and.s%viewport_style/=viewport_wireframe
        if(direct)then
            call intersect_cad(s,camera,[x,y],exact,.false.)
            if(exact%unresolved)then
                if(present(details))details=exact
                return
            end if
        end if
        if(.not.direct.or.mode/=pick_face)then
            call project_scene(s,camera,objects,clip=cursor_clip(s,x,y),highlights=.false.,pointer_query=.true.)
        end if
        if(s%viewport_style==viewport_wireframe)then
            depth_limit=-huge(1.0_dp)
            best=0
            classification=pick_vertex
            if(mode==pick_automatic.or.mode==pick_vertex)then
                call choose_scene_feature(camera,s,objects,1,size(objects),pick_vertex,[x,y],depth_limit,best,which)
            end if
            if(best==0.and.(mode==pick_automatic.or.mode==pick_edge))then
                classification=pick_edge
                call choose_scene_feature(camera,s,objects,1,size(objects),pick_edge,[x,y],depth_limit,best,which)
            end if
            if(best==0)return
            kind=objects(best)%kind; variant=objects(best)%variant
            if(present(element))element=classification
            if(present(number))number=which
            return
        end if
        call pick_mesh_cell(s,x,y,mesh,part,cell,face,view_depth=mesh_depth,opaque_only=.true.)
        mesh_owner=0
        mesh_kind=0
        if(mesh>0)then
            mesh_owner=s%document%meshes(mesh)%parts(part)%variant
            mesh_kind=s%document%meshes(mesh)%kind
        end if
        depth_bias=0.85_dp/camera%scale
        if(mesh>0)depth_bias=depth_bias*camera%projection_weight(mesh_depth)
        if(direct.and.mode==pick_face)then
            ! A precise face query never needs even a local display grid.
            if(exact%kind==0)return
            depth=dot_product(camera%basis(3,:),exact%point-camera%center)
            if(depth<mesh_depth-depth_bias.and.(exact%kind/=mesh_kind.or.exact%object/=mesh_owner))return
            kind=exact%kind
            variant=exact%object
            if(present(element))element=pick_face
            if(present(number))number=exact%face
            if(present(details))details=exact
            return
        end if
        best_depth=-huge(1.0_dp)
        best_distance=huge(1.0_dp)
        best=0; best_side=0
        do i=1,size(objects)
            associate(object=>objects(i))
                if(.not.pickable_object(s,object))cycle
                if(object%kind==1)then
                    if(mode==pick_face)cycle
                    call nearest_curve_parameter(camera,object%points,[x,y],parameter,hit,distance,depth)
                    if(distance<=(0.5_dp*curve_radius(s))**2)distance=0.0_dp
                    if(distance>curve_radius(s)**2)hit=.false.
                    side=1
                else if(direct)then
                    if(object%kind/=exact%kind.or.object%variant/=exact%object)cycle
                    side=exact%face
                    depth=dot_product(camera%basis(3,:),exact%point-camera%center)
                    distance=0
                    hit=.true.
                else
                    call nearest_patch_face(camera,object,[x,y],hit,distance,depth,side)
                end if
                if(.not.hit.or.distance>best_distance)cycle
                if(depth<mesh_depth-depth_bias)then
                    if(object%kind/=mesh_kind.or.object%variant/=mesh_owner)cycle
                end if
                if(distance==best_distance.and.depth<best_depth)cycle
                if(distance==best_distance.and.depth==best_depth.and..not.object%selected.and.best/=0)cycle
                best=i; best_side=side
                best_depth=depth; best_distance=distance
            end associate
        end do
        if(.not.wants_feature)then
            if(best==0)return
            kind=objects(best)%kind; variant=objects(best)%variant
            return
        end if

        depth_limit=-huge(1.0_dp)
        if(best_distance==0.0_dp)depth_limit=best_depth-6.0_dp*camera%projection_weight(best_depth)/camera%scale
        if(mesh>0)then
            if(best==0)then
                depth_limit=max(depth_limit,mesh_depth-depth_bias)
            else if(objects(best)%kind/=mesh_kind.or.objects(best)%variant/=mesh_owner)then
                depth_limit=max(depth_limit,mesh_depth-depth_bias)
            end if
        end if
        which=0
        first=1; last=size(objects)
        if(mode==pick_automatic.and.best>0)then
            first=best; last=best
        end if
        select case(mode)
        case(pick_automatic)
            call choose_scene_feature(camera,s,objects,first,last,pick_vertex,[x,y],depth_limit,i,which)
            classification=pick_vertex
            if(i==0)then
                call choose_scene_feature(camera,s,objects,first,last,pick_edge,[x,y],depth_limit,i,which)
                classification=pick_edge
            end if
            if(i==0.and.best>0)then
                i=best; which=best_side; classification=merge(pick_edge,pick_face,objects(best)%kind==1)
                if(which==0)classification=0
            end if
        case(pick_face)
            i=best; which=best_side; classification=pick_face
            if(which==0)i=0
        case(pick_edge,pick_vertex)
            call choose_scene_feature(camera,s,objects,first,last,mode,[x,y],depth_limit,i,which)
            classification=mode
        case default
            return
        end select
        if(i==0)return
        kind=objects(i)%kind; variant=objects(i)%variant
        if(present(element))element=classification
        if(present(number))number=which
        if(present(details).and.direct.and.classification==pick_face)details=exact
    end subroutine pick_scene_patch

    real(dp) function opaque_patch_depth(s,x,y) result(depth)
        type(studio_t),intent(in) :: s
        real(dp),intent(in) :: x,y
        type(camera_t) :: camera
        type(projected_patch),allocatable :: objects(:)
        real(dp) :: candidate,distance
        type(ray_hit) :: exact
        logical :: hit
        integer :: i,side

        depth=-huge(1.0_dp)
        if(.not.s%display%geometry.or.s%viewport_style==viewport_wireframe)return
        if(.not.prepare_camera(s,camera))return
        if(s%options%nurbs())then
            call intersect_cad(s,camera,[x,y],exact,.true.)
            if(exact%unresolved)depth=huge(depth)
            if(exact%kind/=0)then
                depth=dot_product(camera%basis(3,:),exact%point-camera%center)
                depth=depth-0.85_dp*camera%projection_weight(depth)/camera%scale
            end if
            return
        end if
        call project_scene(s,camera,objects,clip=cursor_clip(s,x,y),highlights=.false.,pointer_query=.true.)
        do i=1,size(objects)
            associate(object=>objects(i))
                if(object%kind==1)cycle
                if(.not.object%opaque.and..not.allocated(object%faces))cycle
                if(object%selected.and..not.s%layers(1))cycle
                if(mesh_replaces_patch_fill(s,object%kind,object%variant))cycle
                call nearest_patch_face(camera,object,[x,y],hit,distance,candidate,side,minimum_opacity=255)
                if(hit.and.distance==0.0_dp)depth=max(depth,candidate)
            end associate
        end do
        if(depth> -huge(depth))depth=depth-0.85_dp*camera%projection_weight(depth)/camera%scale
    end function opaque_patch_depth

    pure real(dp) function curve_radius(s) result(radius)
        type(studio_t),intent(in) :: s
        ! Standalone curves have a wider hit area than patch edges.
        radius=s%options%value(opt_edge)*(10.0_dp/7.0_dp)
    end function

    pure function cursor_clip(s,x,y) result(clip)
        type(studio_t),intent(in) :: s
        real(dp) :: radius
        real(dp),intent(in) :: x,y
        real(dp) :: clip(4)

        radius=max(s%options%value(opt_snap),s%options%value(opt_vertex),curve_radius(s))
        clip=[x-radius,y-radius,x+radius,y+radius]
    end function cursor_clip

    logical function pickable_object(s,object) result(pickable)
        type(studio_t), intent(in) :: s
        type(projected_patch), intent(in) :: object
        pickable=.not.object%selected.or.any(s%layers([1,2,parameter_lines_layer]))
        if((s%section%mode>0.and.object%kind==3).or.s%document%field_view%mesh>0)then
            pickable=pickable.and..not.mesh_replaces_patch_fill(s,object%kind,object%variant)
        end if
    end function pickable_object

    subroutine choose_scene_feature(camera,s,objects,first,last,feature,click,depth_limit,best,number)
        type(camera_t),intent(in) :: camera
        type(studio_t),intent(in) :: s
        type(projected_patch),intent(in) :: objects(:)
        integer,intent(in) :: first,last,feature
        real(dp),intent(in) :: click(2),depth_limit
        integer,intent(out) :: best,number
        integer :: i,candidate
        real(dp) :: distance,depth,best_distance,best_depth

        best=0; number=0
        best_distance=huge(1.0_dp); best_depth=-huge(1.0_dp)
        do i=first,last
            if(.not.pickable_object(s,objects(i)))cycle
            if(feature==pick_vertex)then
                call nearest_patch_vertex(s,camera,objects(i),click,depth_limit,candidate,distance,depth)
            else
                call nearest_patch_edge(s,camera,objects(i),click,depth_limit,candidate,distance,depth)
            end if
            if(candidate==0.or.distance>best_distance)cycle
            if(distance==best_distance.and.depth<best_depth)cycle
            best=i; number=candidate; best_distance=distance; best_depth=depth
        end do
    end subroutine choose_scene_feature

    pure subroutine nearest_patch_vertex(s,camera,object,click,depth_limit,vertex,distance,depth)
        type(studio_t),intent(in) :: s
        type(camera_t),intent(in) :: camera
        type(projected_patch),intent(in) :: object
        real(dp),intent(in) :: click(2),depth_limit
        integer,intent(out) :: vertex
        real(dp),intent(out) :: distance,depth
        real(dp) :: candidate(3),d
        integer :: i,node

        vertex=0; distance=s%options%value(opt_vertex)**2; depth=-huge(1.0_dp)
        do i=1,2**object%kind
            node=corner_sample(object%counts,object%kind,i)
            candidate=object%points(:,node)
            if(.not.camera%is_visible(candidate(3)))cycle
            if(candidate(3)<depth_limit)cycle
            d=sum((candidate(:2)-click)**2)
            if(d>distance.or.(d==distance.and.candidate(3)<depth))cycle
            vertex=i; distance=d; depth=candidate(3)
        end do
    end subroutine nearest_patch_vertex

    subroutine nearest_patch_edge(s,camera,object,click,depth_limit,edge,distance,depth)
        type(studio_t),intent(in) :: s
        type(camera_t),intent(in) :: camera
        type(projected_patch),intent(in) :: object
        real(dp),intent(in) :: click(2),depth_limit
        integer,intent(out) :: edge
        real(dp),intent(out) :: distance,depth
        real(dp) :: a(3),b(3),fraction,z,d
        real(dp),allocatable :: points(:,:)
        integer :: i,j,sides(2)

        edge=0; distance=s%options%value(opt_edge)**2; depth=-huge(1.0_dp)
        do i=1,edge_total(object%kind)
            points=projected_edge(object,i,sides)
            do j=1,size(points,2)-1
                a=points(:,j); b=points(:,j+1)
                call nearest_projected_segment(camera,click,a,b,d,fraction)
                if(d>distance)cycle
                z=a(3)+fraction*(b(3)-a(3))
                if(z<depth_limit.or.(d==distance.and.z<depth))cycle
                edge=i; distance=d; depth=z
            end do
        end do
    end subroutine nearest_patch_edge

    subroutine nearest_patch_face(camera,object,click,hit,distance,depth,face,normalized,minimum_opacity,snap_radius)
        real(dp),optional,intent(in) :: snap_radius
        type(camera_t),intent(in) :: camera
        type(projected_patch), intent(in) :: object
        real(dp), intent(in) :: click(2)
        logical, intent(out) :: hit
        real(dp), intent(out) :: distance,depth
        integer,intent(out) :: face
        real(dp),intent(out),optional :: normalized(3)
        integer,intent(in),optional :: minimum_opacity
        logical :: eligible(6)
        integer :: side,axes(2),counts(2)
        real(dp) :: padding

        distance=huge(1.0_dp); depth=-huge(1.0_dp)
        face=0; hit=.false.
        padding=0.0_dp
        if(present(normalized))then
            normalized=0.0_dp
            if(present(snap_radius))padding=snap_radius
        end if
        if(object%kind==3)then
            ! Geometry picks ignore appearance. Only snapping and mesh occlusion filter faces.
            eligible=.true.
            if(present(minimum_opacity).and.allocated(object%faces))eligible=object%faces%opacity>=minimum_opacity
            do side=1,6
                if(.not.eligible(side))cycle
                call projected_face_axes(object,side,axes,counts)
                call test_face(object%boundary(:,object%offset(side-1)+1:object%offset(side)),side,axes,counts)
            end do
        else
            call projected_face_axes(object,1,axes,counts)
            call test_face(object%points,1,axes,counts)
        end if
        if(hit.or.present(normalized))return
        if(object%kind==3)then
            do side=1,6
                if(.not.eligible(side))cycle
                call test_vertices(object%boundary(:,object%offset(side-1)+1:object%offset(side)))
            end do
        else
            call test_vertices(object%points)
        end if
    contains
        subroutine test_face(points,side,axes,counts)
            real(dp),intent(in) :: points(:,:)
            integer,intent(in) :: side,axes(2),counts(2)
            integer :: offsets(4),i,j,base,vertices(4),stride,axis,strip_start,strip_end
            real(dp) :: weight(4),d,screen_distance,corners(3,4)
            logical :: inside,crosses_near

            if(any(counts<2))return
            crosses_near=.false.
            if(camera%distance>0)then
                if(.not.camera%is_visible(minval(points(3,:))))return
                crosses_near=.not.camera%is_visible(maxval(points(3,:)))
            end if
            if(.not.crosses_near)then
                if(any(click<minval(points(:2,:),dim=2)-padding).or.any(click>maxval(points(:2,:),dim=2)+padding))return
            end if
            stride=counts(1)
            offsets=cad_grid%quad_offsets(stride)
            do j=1,counts(2)-1
                strip_start=1+(j-1)*stride
                strip_end=(j+1)*stride
                if(.not.crosses_near)then
                    if(any(click<minval(points(:2,strip_start:strip_end),dim=2)-padding))cycle
                    if(any(click>maxval(points(:2,strip_start:strip_end),dim=2)+padding))cycle
                end if
                do i=1,stride-1
                    base=strip_start+i-1
                    vertices=base+offsets
                    corners=points(:,vertices)
                    if(.not.crosses_near.or.camera%is_visible(maxval(corners(3,:))))then
                        if(any(click<minval(corners(:2,:),dim=2)-padding).or.any(click>maxval(corners(:2,:),dim=2)+padding))cycle
                    end if
                    screen_distance=0
                    if(present(normalized))then
                        call nearest_quad_point(camera,corners,click,min(distance,padding**2),weight,screen_distance)
                        if(screen_distance>padding**2.or.screen_distance>distance)cycle
                        d=dot_product(weight,corners(3,:))
                    else
                        call default_raster%projected_face_hit(corners,click,weight,d,inside,camera=camera)
                        if(.not.inside)cycle
                    end if
                    if(screen_distance==distance.and.d<depth)cycle
                    distance=screen_distance
                    depth=d; face=side
                    hit=.true.
                    if(present(normalized))then
                        normalized(axes(1))=(i-1+weight(2)+weight(3))/(stride-1)
                        normalized(axes(2))=(j-1+weight(3)+weight(4))/(counts(2)-1)
                        if(object%kind==3)then
                            axis=(side+1)/2
                            normalized(axis)=real(mod(side+1,2),dp)
                        end if
                    end if
                end do
            end do
        end subroutine test_face

        subroutine test_vertices(points)
            real(dp),intent(in) :: points(:,:)
            integer :: i
            real(dp) :: d

            if(any(click<minval(points(:2,:),dim=2)-8.0_dp).or.any(click>maxval(points(:2,:),dim=2)+8.0_dp))return
            do i=1,size(points,2)
                if(.not.camera%is_visible(points(3,i)))cycle
                d=sum((points(:2,i)-click)**2)
                if(d>64.0_dp.or.d>=distance)cycle
                distance=d; depth=points(3,i)
                hit=.true.
            end do
        end subroutine test_vertices
    end subroutine nearest_patch_face

    subroutine pick_live_viewport(s,x,y)
        type(studio_t), intent(inout) :: s
        real(dp), intent(in) :: x,y
        type(camera_t) :: camera
        real(dp), allocatable :: projected(:,:)
        real(dp) :: width,height,uv(2)
        integer :: counts(3),dimension,directions(2),i
        logical :: hit

        width=real(s%surface%width(),dp)
        height=real(s%surface%height(),dp)
        if (.not.in_drawable_view(width,height,x,y)) return
        if (.not.active_patch_visible(s)) return
        if (.not.any(s%layers([1,2,parameter_lines_layer]))) return
        if (.not.prepare_camera(s,camera)) return
        counts=s%live_scene%sample_counts
        dimension=s%live_scene%dimension
        directions=[1,2]
        if (dimension==3) then
            directions=s%slice_axes()
            if (.not.has_slice(s,counts)) return
            if (.not.show_volume_slice(s)) return
            call project_points(s,camera,projected,s%live_slice)
        else
            call project_points(s,camera,projected,s%live_scene%points)
        end if

        if (dimension==1) then
            call nearest_curve_parameter(camera,projected,[x,y],uv(1),hit)
        else
            call pick_sample_grid(camera,projected,counts(directions(1)),counts(directions(2)),[x,y],uv,hit)
        end if
        if (.not.hit) return
        do i=1,min(dimension,2)
            uv(i)=min(1.0_dp,max(0.0_dp,uv(i)))
            select case(directions(i))
            case(1)
                call s%probe_u%setValue(uv(i))
            case(2)
                call s%probe_v%setValue(uv(i))
            case default
                call s%probe_w%setValue(uv(i))
            end select
        end do
    end subroutine pick_live_viewport

end module forcad_studio_viewport_scene
