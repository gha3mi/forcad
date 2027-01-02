module test_studio_join_widgets
    use test_studio_checks, only: check_result, require_result, setup_failed
    use forcad_studio_commands, only: color_command, find_command, multipatch_ribbon_tab, interface_guides_command, &
        interface_issues_command, undo_patch_command, show_inspector_command, toggle_panel_command_base, &
        toggle_inspector_command, canvas_command
    use forcad_studio_state, only: studio_t, initialize_state
    use qt, only: QWidget, QLineEdit, QTimer_singleShot, QApplication_activeModalWidget, QApplication_processEvents, &
        QEvent_MouseButtonPress, QEvent_MouseMove, QEvent_MouseButtonRelease, Qt_LeftButton, Qt_NoButton, &
        QJsonObject, QPushButton, QJsonArray, QCheckBox, QTableWidget, QTableWidgetItem, QTreeWidgetItem
    use forcad_studio_construction, only: construct_studio_primitive
    use forcad_studio_edit_history, only: document_undo_stamp
    use forcad_studio_ui, only: build_ui, invoke_command, select_multipatch_group, rebuild_project_tree, &
        apply_workspace_selection_batch, generate_workspace_mesh, select_project_mesh, set_workspace_material, &
        set_workspace_texture
    use forunittest, only: unit_tests
    use, intrinsic :: iso_fortran_env, only: int64
    use forcad_studio_viewport_camera, only: frame_workspace_scene, workspace_view_hit
    use forcad_studio_labels, only: integer_text
    use forcad_studio_command_registry, only: registered_command
    use forcad_studio_operations, only: execute_operation
    use forcad_render, only: texture_mapping_t => texture_mapping, projection_planar
    use forcad_core, only: topology, rk
    use forcad_studio_multipatch, only: multipatch_join, same_join, multipatch_draft
    use forcad_studio_multipatch_dialog, only: show_orientation, read_orientation
    use forcad_studio_core_primitives, only: line_shape, rectangle_shape, box_shape
    use forcad_studio_interface_display, only: join_category, join_labels, position_join, first_join, tangent_join, &
        second_join, curvature_join, higher_join, free_join, invalid_join, ambiguous_join, unjoined_pair, &
        show_issues, interface_display, prepare_interfaces
    use forcad_studio_patch_groups, only: save_multipatch
    use forcad_studio_scene, only: refresh_studio_scene, studio_scene_set_visible, set_studio_material
    use forcad_studio_viewport_joins, only: interface_hit, interface_description, legend_boxes
    use forcad_studio_project_tree, only: scene_filter_multipatches, scene_filter_all
    use forcad_studio_selection, only: selection_patch, selection_target_t, selection_replace
    use test_studio_widget_fixtures, only: send_mouse
    implicit none(type, external)
    private

    public :: check_join_display, check_join_orientation

    character(*), parameter :: check_group = 'studio_join_widgets'

contains

    subroutine check_join_display(ut,ti,directory)
        type(unit_tests),intent(inout) :: ut
        integer,intent(inout) :: ti
        character(*),intent(in) :: directory
        integer,parameter :: shapes(*)=[line_shape,rectangle_shape,box_shape]
        character(7),parameter :: names(*)=[character(7)::'Curve','Surface','Volume']
        type(studio_t),target :: s
        type(multipatch_draft) :: group
        type(interface_display) :: issues
        type(QJsonObject) :: args,result
        character(:),allocatable :: error
        real(rk) :: boxes(4,size(join_labels)),point(2)
        integer(int64) :: before
        integer :: kind,id,neighbor_id,g,k,n
        logical :: ok

        call check_result(ut, ti, check_group, 'Join orders distinguish parametric and geometric constraints', &
            join_category(multipatch_join(continuity=1),.true.)==first_join.and. &
            join_category(multipatch_join(continuity=1,geometric=.true.),.true.)==tangent_join.and. &
            join_category(multipatch_join(continuity=2),.true.)==second_join.and. &
            join_category(multipatch_join(continuity=2,geometric=.true.),.true.)==curvature_join.and. &
            join_category(multipatch_join(continuity=3),.true.)==higher_join.and. &
            join_category(multipatch_join(continuity=1),.false.)==invalid_join)
        call initialize_state(s)
        call build_ui(s,empty_document=.true.)
        call check_command_registry(ut,ti,s)
        call s%document%set_directory(directory)
        call s%window%resize(1180,740)
        call s%window%show()
        call s%widgets%ribbon_tabs%setCurrentIndex(multipatch_ribbon_tab)
        call QApplication_processEvents()
        do k=1,3
            call construct_studio_primitive(shapes(k),trim(names(k)),[0,0,0]*1.0_rk,[4,3,2]*1.0_rk,kind,id,error,s%document%patches)
            if (setup_failed(ut, ti, check_group, error)) return
            call s%document%patches%split(kind,1,0.5_rk,neighbor_id,error,patch_id=id)
            if (setup_failed(ut, ti, check_group, error)) return
            group%kind=kind
            group%name=trim(names(k))//' pair'
            group%members=[id,neighbor_id]
            group%joins=[multipatch_join(patch_a=id,side_a=2,patch_b=neighbor_id,side_b=1)]
            g=0
            call save_multipatch(s%document%multipatches,g,group,error,s%document%patches)
            if (setup_failed(ut, ti, check_group, error)) return
            call refresh_studio_scene(s%document%scene,s%document%patches)
            call rebuild_project_tree(s)
            if(k==3)call check_scene_search()
            call select_multipatch_group(s,g,reveal=.false.)
            call frame_workspace_scene(s)
            before=document_undo_stamp(s%document)
            if(k==1)then
                args=QJsonObject()
                call args%insert('command','multipatch.colors')
                call execute_operation(s,'execute',args,result)
                call check_result(ut, ti, check_group, &
                    'The Assistant runs the registered patch color command',result%boolValue('ok').and.s%join_view%colors)
                call result%delete()
                call args%delete()
                call invoke_command(s,interface_guides_command)
            end if
            call s%surface%update()
            call QApplication_processEvents()
            call QApplication_processEvents()
            if (.not. require_result(ut, ti, check_group, 'Find interface paths', &
                allocated(s%interface_paths))) return
            if (.not. require_result(ut, ti, check_group, 'Find shared boundary', &
                allocated(s%interface_paths(1)%points))) return
            n=size(s%interface_paths(1)%points,2)
            point=s%interface_paths(1)%points(:2,1+n/2)
            ok=workspace_view_hit(s,point(1),point(2)).and.interface_hit(s,point(1),point(2))==1
            ok=ok.and.s%join_view%totals(position_join)==1.and.index(interface_description(s,1),'Verified')>0
            call check_result(ut, ti, check_group, &
                trim(names(k))//' shared boundary is pickable once',ok.and.s%interface_paths(2)%index==0)
            call check_result(ut, ti, check_group, trim(names(k))//' adjacent patches have distinct display colors', &
                s%join_view%color_index(id)/=s%join_view%color_index(neighbor_id))
            s%canvas_gesture%frame_time_ms=0
            call send_mouse(s%surface, QEvent_MouseMove,point,Qt_NoButton,Qt_NoButton)
            call check_result(ut, ti, check_group, trim(names(k))//' hover identifies the saved join',s%join_view%hover==1)
            call click(point)
            call check_result(ut, ti, check_group, &
                trim(names(k))//' click exposes the applicable orientation controls',s%join_view%selected==1.and. &
                s%join_bar%row%isVisible().and.(s%join_bar%reverse%isVisible().eqv.(k==2)).and. &
                (s%join_bar%swap%isVisible().eqv.(k==3)).and.(s%join_bar%flip(1)%isVisible().eqv.(k==3)).and. &
                (s%join_bar%flip(2)%isVisible().eqv.(k==3)))
        end do
        call s%join_bar%swap%setChecked(.true.)
        call check_result(ut, ti, check_group, &
            'Invalid axis swap preserves the saved join',.not.s%join_bar%swap%isChecked().and. &
            document_undo_stamp(s%document)==before)
        call legend_boxes(s,boxes)
        point=boxes(:2,position_join)+8
        call click(point)
        call check_result(ut, ti, check_group, &
            'Legend isolates an order and dismisses the editor',s%join_view%filter==position_join.and.s%join_view%selected==0)
        call click(point)
        call check_result(ut, ti, check_group, 'Legend restores all orders',s%join_view%filter==0)
        call studio_scene_set_visible(s%document%scene,3,id,.false.,catalog=s%document%patches)
        call s%surface%update()
        call QApplication_processEvents()
        call check_result(ut, ti, check_group, 'Visible neighbor retains the shared face of a hidden member', &
            s%interface_paths(1)%index==0.and.s%interface_paths(2)%index==1)
        call studio_scene_set_visible(s%document%scene,3,id,.true.,catalog=s%document%patches)
        call invoke_command(s,interface_issues_command)
        call check_result(ut, ti, check_group, &
            'A connected pair has no issues',s%join_view%mode==show_issues.and.sum(s%join_view%totals)==0.and. &
            len(s%join_view%issue_error)==0.and..not.s%widgets%ribbon%interface_guides_action%isChecked())
        deallocate(group%joins)
        issues%mode=show_issues
        call prepare_interfaces(issues,g,before,s%document%document_revision,group,s%document%multipatches%groups(g)%validation, &
            s%document%patches)
        call check_result(ut, ti, check_group, &
            'Matching faces without a saved join are reported separately',issues%totals(unjoined_pair)==1.and.issues%stored==0)
        call invoke_command(s,interface_guides_command)
        call QApplication_processEvents()
        call QApplication_processEvents()
        point=s%interface_paths(1)%points(:2,1+n/2)
        call click(point)
        call check_result(ut, ti, check_group, &
            'Inspecting joins leaves history untouched',document_undo_stamp(s%document)==before)
        call s%join_bar%mode%setCurrentIndex(0)
        call check_result(ut, ti, check_group, &
            'Editing a join refreshes the legend',s%join_view%totals(free_join)==1.and.document_undo_stamp(s%document)/=before)
        call invoke_command(s,undo_patch_command)
        call check_result(ut, ti, check_group, &
            'One Undo restores the original join',s%document%multipatches%groups(g)%definition%joins(1)%continuity==0.and. &
            document_undo_stamp(s%document)==before)
        call check_panel_switches()
        call assembly_finish()
        call batch()
        call shared_texture()
        call construct_studio_primitive(box_shape,'Overlapping neighbor',[2,0,0]*1.0_rk,[2,3,2]*1.0_rk,kind,id,error, &
            s%document%patches)
        if (setup_failed(ut, ti, check_group, error)) return
        group%members=[group%members,id]
        issues=interface_display(mode=show_issues)
        call prepare_interfaces(issues,g,document_undo_stamp(s%document),s%document%document_revision,group, &
            s%document%multipatches%groups(g)%validation,s%document%patches)
        call check_result(ut, ti, check_group, &
            'Coincident neighbors make a shared face ambiguous',issues%totals(ambiguous_join)>=2)
        call s%window%delete()
    contains
        subroutine check_panel_switches()
            integer :: mesh
            integer(int64) :: stamp

            call invoke_command(s,show_inspector_command)
            call select_multipatch_group(s,g,reveal=.false.)
            call check_result(ut, ti, check_group, 'Multipatch selection keeps Inspector and closes patch plots', &
                s%panels(8)%isVisible().and..not.s%panels(5)%isVisible().and..not.s%panels(6)%isVisible())
            call generate_workspace_mesh(s,[2,2,2],mesh,error,conforming=.true.)
            if (setup_failed(ut, ti, check_group, error)) return
            stamp=document_undo_stamp(s%document)
            call select_multipatch_group(s,g,reveal=.false.)
            call invoke_command(s,show_inspector_command)
            call select_project_mesh(s,mesh)
            call QApplication_processEvents()
            call check_result(ut, ti, check_group, 'Switching to a mesh leaves Inspector visible and checked', &
                s%selected_mesh==mesh.and.s%panels(8)%isVisible().and.s%panel_actions(8)%isChecked())
            call s%parameters%parameters%click()
            call s%parameters%search%setText('Len')
            call s%window%resize(800,600)
            call QApplication_processEvents()
            call invoke_command(s,toggle_panel_command_base+1)
            call check_result(ut, ti, check_group, 'A compact Scene temporarily covers Inspector',s%panels(1)%isVisible().and. &
                .not.s%panels(8)%isVisible().and.s%widgets%inspector_requested)
            call invoke_command(s,canvas_command)
            call invoke_command(s,canvas_command)
            call check_result(ut, ti, check_group, &
                'Canvas mode preserves the preferred narrow panel',s%panels(1)%isVisible().and. &
                .not.s%panels(8)%isVisible().and.s%widgets%inspector_requested)
            call s%window%resize(1180,740)
            call QApplication_processEvents()
            call check_result(ut, ti, check_group, &
                'Widening restores the requested panels and parameter search',s%panels(1)%isVisible().and. &
                s%panels(8)%isVisible().and.s%parameters%page%isVisible().and.s%parameters%search%text()=='Len')
            call invoke_command(s,canvas_command)
            call invoke_command(s,toggle_inspector_command)
            call check_result(ut, ti, check_group, &
                'Inspector shortcut restores the current page outside canvas mode',.not.s%canvas_only.and. &
                s%panels(8)%isVisible().and.s%parameters%page%isVisible().and.s%parameters%search%text()=='Len')
            call invoke_command(s,toggle_inspector_command)
            call select_multipatch_group(s,g,reveal=.false.)
            call invoke_command(s,canvas_command)
            call invoke_command(s,canvas_command)
            call check_result(ut, ti, check_group, 'An explicitly closed Inspector stays closed after canvas mode', &
                .not.s%panels(8)%isVisible().and.document_undo_stamp(s%document)==stamp)
        end subroutine check_panel_switches

        subroutine assembly_finish()
            integer :: a,b
            integer(int64) :: stamp
            logical :: changed
            character(:),allocatable :: problem

            call select_multipatch_group(s,g,reveal=.false.)
            a=group%members(1)
            b=group%members(2)
            call set_studio_material(s%document%scene,3,a,metallic=80)
            stamp=document_undo_stamp(s%document)
            call invoke_command(s,color_command)
            call check_result(ut, ti, check_group, &
                'Mixed assembly finishes stay unset in the editor',s%material%active.and.s%material%field(3)%text()=='')
            call s%material%field(3)%setText('37')
            call set_workspace_material(s,changed,problem,roughness=44)
            call check_result(ut, ti, check_group, &
                'Refreshing another property keeps the pending edit',s%material%field(3)%text()=='37'.and. &
                s%material%field(4)%text()=='44')
            call s%material%field(3)%setText('')
            associate(entries=>s%document%scene%catalog(3)%entries)
                call check_result(ut, ti, check_group, &
                    'One finish edit preserves individual values on both volumes',changed.and.len(problem)==0.and. &
                    all(entries([a,b])%roughness==44).and.entries(a)%metallic==80.and.entries(b)%metallic==-1)
            end associate
            call invoke_command(s,undo_patch_command)
            associate(entries=>s%document%scene%catalog(3)%entries)
                call check_result(ut, ti, check_group, &
                    'One Undo restores both volume finishes',document_undo_stamp(s%document)==stamp.and. &
                    all(entries([a,b])%roughness==-1).and.entries(a)%metallic==80)
            end associate
        end subroutine assembly_finish

        subroutine batch()
            use forcad_studio_commands, only: translucent_command
            use forcad_studio_selection, only: selection_assembly
            use forcad_studio_mcp_effects, only: studio_tool_effect,studio_tool_result_effect
            use forcad_studio_ai_results, only: result_history,tool_link,link_t=>result_link
            type(selection_target_t) :: pair(2),mixed(3)
            type(studio_tool_effect) :: effect
            type(result_history) :: history
            type(link_t) :: link
            type(QJsonObject) :: request
            integer(int64) :: stamp
            integer :: a,b
            logical :: matched

            a=group%members(1)
            b=group%members(2)
            pair=[selection_target_t(selection_patch,a,3),selection_target_t(selection_patch,b,3)]
            mixed=[selection_target_t(selection_assembly,g),pair(1),selection_target_t(selection_assembly,2)]
            stamp=document_undo_stamp(s%document)
            call apply_workspace_selection_batch(s,pair,selection_replace)
            call check_result(ut, ti, check_group, 'Material and translucency are enabled for a patch selection', &
                s%widgets%material_color_action%isEnabled().and.s%widgets%translucent_action%isEnabled())
            if(.not.s%material%active)call invoke_command(s,color_command)
            call check_result(ut, ti, check_group, &
                'The batch editor leaves mixed metallic values blank',s%material%active.and.s%material%field(3)%text()=='')

            args=QJsonObject()
            call args%insert('roughness',33)
            call execute_operation(s,'set_material',args,result)
            associate(entries=>s%document%scene%catalog(3)%entries)
                call check_result(ut, ti, check_group, 'One Assistant edit preserves other values on both patches', &
                    result%boolValue('ok').and.result%intValue('patch_count')==2.and.all(entries([a,b])%roughness==33).and. &
                    entries(a)%metallic==80.and.entries(b)%metallic==-1)
            end associate
            effect=studio_tool_result_effect(s,'set_material',args,result,.true.)
            link=tool_link('set_material',effect)
            call check_result(ut, ti, check_group, &
                'The result links to the whole edited selection',size(link%targets)==2.and.effect%undoable)

            ! A successful edit only resolves a failure from the same turn, document, targets and operation.
            link%stamp=stamp
            call link%allow_correction('set_material',args)
            call history%append(link)
            link%stamp=effect%stamp
            matched=history%recovered(1,1,'set_material',args,stamp,link)
            call check_result(ut, ti, check_group, 'Earlier turns cannot be relabelled',.not.matched)
            matched=history%recovered(1,0,'set_light_source',args,stamp,link)
            call check_result(ut, ti, check_group, 'Unrelated edits leave the failure visible',.not.matched)
            link%document=link%document+1
            matched=history%recovered(1,0,'set_material',args,stamp,link)
            call check_result(ut, ti, check_group, 'Another document cannot resolve a failed edit',.not.matched)
            link%document=effect%document_revision
            link%targets(1)%id=0
            matched=history%recovered(1,0,'set_material',args,stamp,link)
            call check_result(ut, ti, check_group, 'Changing the edit target keeps the failure visible',.not.matched)
            link=tool_link('set_material',effect)
            matched=history%recovered(1,0,'set_material',args,stamp,link)
            call check_result(ut, ti, check_group, 'A committed correction resolves its original failure',matched)
            matched=history%recovered(1,0,'set_material',args,stamp,link)
            call check_result(ut, ti, check_group, 'A correction cannot be counted twice',.not.matched)
            call result%delete()
            call invoke_command(s,undo_patch_command)
            call check_result(ut, ti, check_group, &
                'One Undo restores both patches after a batch finish',document_undo_stamp(s%document)==stamp.and. &
                all(s%document%scene%catalog(3)%entries([a,b])%roughness==-1))

            call apply_workspace_selection_batch(s,pair,selection_replace)
            call invoke_command(s,translucent_command)
            call check_result(ut, ti, check_group, &
                'The translucency shortcut changes all selected patches',all(s%document%scene%catalog(3)%entries([a, &
                b])%opacity==112))
            call invoke_command(s,undo_patch_command)
            call apply_workspace_selection_batch(s,pair,selection_replace)
            call args%remove('roughness')
            call args%insert('reset',.true.)
            call args%insert('face',1)
            call execute_operation(s,'set_material',args,result)
            call check_result(ut, ti, check_group, &
                'A face override cannot silently affect a batch',.not.result%boolValue('ok').and. &
                document_undo_stamp(s%document)==stamp.and.result%intValue('selection_count')==2)
            call result%delete()
            call args%remove('face')
            call args%remove('reset')
            call args%insert('roughness',33)
            call apply_workspace_selection_batch(s,[pair(1),selection_target_t(selection_assembly,1)],selection_replace)
            call execute_operation(s,'set_material',args,result)
            call check_result(ut, ti, check_group, &
                'An incompatible curve rejects the entire finish',.not.result%boolValue('ok').and. &
                document_undo_stamp(s%document)==stamp.and.s%document%scene%catalog(3)%entries(a)%roughness==-1)
            call result%delete()

            call apply_workspace_selection_batch(s,mixed,selection_replace)
            request=QJsonObject()
            call args%insert('action','create')
            call args%insert('name','Batch')
            call request%insert('command','display.color')
            call request%insert('arguments',args)
            call execute_operation(s,'execute',request,result)
            call check_result(ut, ti, check_group, &
                'Shared surface and volume finish skips duplicate selections', &
                result%boolValue('ok').and.result%intValue('patch_count')==4.and. &
                all(s%document%scene%catalog(3)%entries([a,b])%material_id==1).and. &
                all(s%document%scene%catalog(2)%entries(s%document%multipatches%groups(2)%definition%members)%material_id==1))
            call result%delete()
            call request%delete()
            call args%delete()
            call invoke_command(s,undo_patch_command)
            call check_result(ut, ti, check_group, &
                'One Undo unlinks the whole mixed selection',document_undo_stamp(s%document)==stamp.and. &
                all(s%document%scene%catalog(3)%entries([a,b])%material_id==0).and. &
                all(s%document%scene%catalog(2)%entries(s%document%multipatches%groups(2)%definition%members)%material_id==0))
        end subroutine batch

        subroutine shared_texture()
            use forcad_studio_document, only: texture_placement_warning
            type(QJsonObject) :: request,reply,item,texture
            character(:),allocatable :: problem
            integer(int64) :: stamp
            logical :: changed

            call select_multipatch_group(s,g,reveal=.false.)
            call set_workspace_material(s,changed,problem,action='create',name='Joined')
            if (setup_failed(ut, ti, check_group, problem, changed)) return
            call set_workspace_texture(s,changed,problem,'Joined',field='u', &
                mapping=texture_mapping_t(projection=projection_planar,patch_local=.true.))
            if (setup_failed(ut, ti, check_group, problem, changed)) return
            call check_result(ut, ti, check_group, &
                'Independent patch coordinates flag a possible seam',index(texture_placement_warning(s%document,1),'seam')>0)
            if(.not.s%material%active)call invoke_command(s,color_command)
            call s%material%mode%setCurrentText('Texture')
            stamp=document_undo_stamp(s%document)
            call s%material%texture_frame%setCurrentText('Shared #'//integer_text(neighbor_id))
            call QApplication_processEvents()
            call check_result(ut, ti, check_group, 'A shared texture follows the chosen member of a volume pair', &
                all(s%document%scene%library%items(1)%anchor==[kind,neighbor_id]).and.len(texture_placement_warning(s%document, &
                1))==0)
            call invoke_command(s,undo_patch_command)
            call check_result(ut, ti, check_group, &
                'One Undo restores per-patch mapping',document_undo_stamp(s%document)==stamp.and. &
                all(s%document%scene%library%items(1)%anchor==0))
            request=QJsonObject()
            call request%insert('action','texture')
            call request%insert('name','Joined')
            call request%insert('projection','planar')
            call request%insert('multipatch_id',g)
            call request%insert('anchor_patch',neighbor_id+100)
            call execute_operation(s,'set_material',request,reply)
            call check_result(ut, ti, check_group, 'A patch outside the multipatch cannot become its anchor', &
                .not.reply%boolValue('ok').and.document_undo_stamp(s%document)==stamp)
            call reply%delete()
            call request%insert('anchor_patch',neighbor_id)
            call execute_operation(s,'set_material',request,reply)
            item=reply%objectValue('material')
            texture=item%objectValue('texture')
            call check_result(ut, ti, check_group, &
                'Assistant returns the shared anchor without fixed frame axes',reply%boolValue('ok').and. &
                texture%intValue('anchor_patch')==neighbor_id.and.texture%stringValue('anchor_kind')=='volume'.and. &
                texture%boolValue('anchor_valid').and..not.texture%contains('origin'))
            call texture%delete()
            call item%delete()
            call reply%delete()
            call request%delete()
        end subroutine shared_texture

        subroutine check_scene_search()
            type(QTreeWidgetItem) :: assembly,member
            integer(int64) :: stamp,undo

            associate(tree=>s%widgets%project_browser)
                stamp=tree%stamp
                undo=document_undo_stamp(s%document)
                assembly=tree%multipatch_branch%child(0)
                member=assembly%child(1)
                call assembly%setExpanded(.false.)
                call tree%search%setText('Curve pair')
                call check_result(ut, ti, check_group, 'Scene counts the matching groups and retains the full membership', &
                    tree%multipatch_branch%text(1)=='1'.and.assembly%text(1)=='2')
                call tree%search%setText('PAIR')
                call check_result(ut, ti, check_group, 'A matching multipatch stays compact with its members available', &
                    .not.assembly%isHidden().and..not.assembly%isExpanded().and..not.member%isHidden())
                call tree%filters(1+scene_filter_multipatches)%trigger()
                call check_result(ut, ti, check_group, &
                    'The active Scene filter is identified by name',tree%filter_clear%text()=='Multipatches')
                call tree%filter_clear%click()
                call check_result(ut, ti, check_group, &
                    'Clearing a Scene filter preserves the search',tree%filter_mode==scene_filter_all.and. &
                    tree%search%text()=='PAIR')
                call tree%search%setText(member%text(0))
                call check_result(ut, ti, check_group, &
                    'Searching for a member opens its multipatch',assembly%isExpanded().and..not.member%isHidden())
                call tree%search%clear()
                call check_result(ut, ti, check_group, &
                    'Clearing search restores expansion without rebuild or edit', &
                    .not.assembly%isExpanded().and.tree%multipatch_branch%text(1)=='3'.and. &
                    tree%stamp==stamp.and.document_undo_stamp(s%document)==undo)
            end associate
        end subroutine check_scene_search

        subroutine click(p)
            real(rk),intent(in) :: p(2)
            call send_mouse(s%surface, QEvent_MouseButtonPress,p,Qt_LeftButton,Qt_LeftButton)
            call send_mouse(s%surface, QEvent_MouseButtonRelease,p,Qt_LeftButton,Qt_NoButton)
            call QApplication_processEvents()
        end subroutine click
    end subroutine check_join_display

    subroutine check_join_orientation(ut,ti)
        type(unit_tests),intent(inout) :: ut
        integer,intent(inout) :: ti
        type(QWidget) :: parent
        type(QCheckBox) :: reverse,swap,flip(2)
        type(multipatch_join) :: saved,edited
        character(*),parameter :: uvw='UVW'
        integer :: side,flags,axis,i,axes(3)
        logical :: unchanged,correct

        parent=QWidget()
        reverse=QCheckBox('Reverse',parent)
        swap=QCheckBox('Swap',parent)
        do i=1,2
            flip(i)=QCheckBox('',parent)
        end do
        unchanged=.true.
        correct=.true.
        do side=1,6
            axes=topology%boundary_axes(side)
            do flags=0,15
                saved=multipatch_join(side_b=side,swap=btest(flags,0),flip=[btest(flags,1),btest(flags,2)],reverse=btest(flags,3))
                call show_orientation(3,saved,reverse,swap,flip)
                edited=saved
                call read_orientation(3,edited,reverse,swap,flip)
                unchanged=unchanged.and.same_join(saved,edited)
                do i=1,2
                    axis=axes(i)
                    correct=correct.and.flip(i)%text()=='Flip '//uvw(axis:axis)
                    correct=correct.and.(flip(i)%isChecked().eqv.(saved%flip(i).neqv.saved%reverse))
                end do
                call flip(1)%setChecked(.not.flip(1)%isChecked())
                call read_orientation(3,edited,reverse,swap,flip)
                saved%flip(1)=.not.saved%flip(1)
                correct=correct.and.same_join(saved,edited)
            end do
        end do
        call ut%test(ti)%check(name='A volume join keeps eight face maps under either reversal', &
            group=check_group,res=unchanged,expected=.true.)
        ti=ti+1
        call ut%test(ti)%check(name='Face controls label and flip tangent axes before swapping', &
            group=check_group,res=correct,expected=.true.)
        ti=ti+1
        call parent%delete()
    end subroutine check_join_orientation

    subroutine check_command_registry(ut,ti,s)
        type(unit_tests),intent(inout) :: ut
        integer,intent(inout) :: ti
        type(studio_t),intent(inout),target :: s
        type(QJsonObject) :: args,result,item,schema,fields
        type(QJsonArray) :: matches
        integer(int64) :: before
        integer :: k
        logical,target :: ok
        logical :: grid
        ok=.true.
        do k=1,s%action_count
            if(registered_command(s%action_bindings(k)%command))cycle
            print *, 'Unregistered Studio command',s%action_bindings(k)%command
            ok=.false.
        end do
        call check_result(ut, ti, check_group, 'Every Qt action is accounted for by the registry',ok)
        ok=.true.
        do k=1,size(s%widgets%project_browser%filters)
            if(len_trim(s%widgets%project_browser%filters(k)%stringProperty('statusTip'))==0)ok=.false.
        end do
        call check_result(ut, ti, check_group, 'Every Scene filter explains its scope in the status bar',ok)
        args=QJsonObject()
        call args%insert('query','Rectangle')
        call args%insert('include_schema',.true.)
        call execute_operation(s,'list_commands',args,result)
        matches=result%arrayValue('commands')
        item=matches%objectAt(0)
        schema=item%objectValue('inputSchema')
        fields=schema%objectValue('properties')
        call check_result(ut, ti, check_group, &
            'A rectangle declares just its own inputs and edit policy',item%stringValue('name')=='model.rectangle'.and. &
            fields%contains('values').and.fields%contains('origin').and..not.fields%contains('op').and. &
            .not.fields%contains('steps').and. &
            item%boolValue('requires_review').and.item%boolValue('undoable'))
        call fields%delete()
        call schema%delete()
        call item%delete()
        call matches%delete()
        call result%delete()
        call args%delete()
        args=QJsonObject()
        call args%insert('command','model.rectangle')
        call execute_operation(s,'execute',args,result)
        call check_result(ut, ti, check_group, 'Required inputs are checked before starting a GUI editor', &
            .not.result%boolValue('ok').and.index(result%stringValue('error'),'name')>0.and.s%tool%command==0)
        call result%delete()
        call args%delete()

        before=document_undo_stamp(s%document)
        grid=s%world_grid
        ok=.false.
        call QTimer_singleShot(0,inspect_command_finder,ok)
        call invoke_command(s,find_command)
        call check_result(ut, ti, check_group, 'Compact finder separates shortcuts and disables empty results',ok)
        ok=.false.
        call QTimer_singleShot(0,find_working_grid,ok)
        call invoke_command(s,find_command)
        call check_result(ut, ti, check_group, 'Find Command runs the working grid action',ok.and.(s%world_grid.neqv.grid))
        args=QJsonObject()
        call args%insert('query','working grid')
        call execute_operation(s,'list_commands',args,result)
        matches=result%arrayValue('commands')
        item=matches%objectAt(0)
        call args%delete()
        args=QJsonObject()
        call args%insert('command',item%stringValue('name'))
        call item%delete()
        call matches%delete()
        call result%delete()
        call execute_operation(s,'execute',args,result)
        call check_result(ut, ti, check_group, 'Assistant search restores the grid without Undo', &
            result%boolValue('ok').and.(s%world_grid.eqv.grid).and.document_undo_stamp(s%document)==before)
        call result%delete()
        call args%delete()
    end subroutine check_command_registry

    subroutine inspect_command_finder(data)
        class(*),intent(inout),optional :: data
        type(QWidget) :: dialog
        type(QLineEdit) :: query
        type(QPushButton) :: run
        type(QTableWidget) :: results
        type(QTableWidgetItem) :: label,shortcut

        dialog=QApplication_activeModalWidget()
        call dialog%findChild('studioCommandQuery',query)
        call dialog%findChild('studioCommandResults',results)
        call dialog%findChild('studioCommandRun',run)
        call dialog%resize(460,330)
        call query%setText('Ctrl+O')
        select type(ok=>data)
        type is(logical)
            if(results%rowCount()>0.and.results%columnCount()==2)then
                label=results%item(0,0)
                shortcut=results%item(0,1)
                ok=run%isEnabled().and.label%text()=='Open project…'.and.shortcut%text()=='Ctrl+O'
            end if
            call query%setText('no_such_studio_command')
            ok=ok.and.results%rowCount()==0.and..not.run%isEnabled()
        end select
        call dialog%close()
    end subroutine inspect_command_finder

    subroutine find_working_grid(data)
        class(*),intent(inout),optional :: data
        type(QWidget) :: dialog
        type(QPushButton) :: run
        type(QLineEdit) :: query

        dialog=QApplication_activeModalWidget()
        call dialog%findChild('studioCommandQuery',query)
        call dialog%findChild('studioCommandRun',run)
        call query%setText('working grid')
        select type(ok=>data)
        type is(logical)
            ok=run%isEnabled()
        end select
        if(run%isEnabled())then
            call run%click()
        else
            call dialog%close()
        end if
    end subroutine find_working_grid

end module test_studio_join_widgets
