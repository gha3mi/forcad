module test_studio_section_widgets
    use test_studio_checks, only: check_result, require_result, setup_failed
    use forcad_studio_state, only: studio_t, initialize_state, area_box, area_lasso
    use qt, only: QtfWidget, QImage, QColor, QPainter, QJsonObject, QJsonDocument, QJsonDocument_fromJson, &
        QJsonArray
    use forcad_studio_construction, only: construct_studio_primitive
    use forcad_studio_edit_history, only: document_undo_stamp
    use forcad_studio_ui, only: build_ui
    use forunittest, only: unit_tests
    use, intrinsic :: iso_fortran_env, only: int64
    use forcad_studio_viewport_camera, only: frame_workspace_scene, prepare_camera, look_normal_to_frame, &
        set_viewport_orientation, set_camera_reference, live_viewport_point, set_grid_plane, orbit_live_viewport
    use forcad_studio_sampling_policy, only: quality_settings_t
    use forcad_studio_units, only: unit_mm, unit_cm
    use forcad_render, only: camera_t => camera
    use forcad_core, only: rk, frame_t => frame
    use forcad_studio_multipatch, only: multipatch_join, multipatch_draft
    use forcad_studio_core_primitives, only: box_shape
    use forcad_studio_patch_groups, only: save_multipatch
    use forcad_studio_scene, only: studio_scene_set_visible
    use forcad_studio_selection, only: selection_patch, selection_target_t, pick_face
    use forcad_studio_project_file, only: reset_project_document
    use forcad_studio_mcp_view, only: set_workspace, set_mesh_view
    use forcad_studio_live_viewport, only: paint_live_viewport
    use forcad_studio_mesh_ops, only: read_document_mesh_source, generate_document_mesh, mesh_source_t, &
        mesh_publication_t
    use forcad_studio_viewport_scene, only: pick_scene_patch
    use forcad_studio_viewport_mesh, only: pick_mesh_cell, mesh_section_position
    use forcad_studio_viewport_selection, only: collect_viewport_region
    implicit none(type, external)
    private

    public :: check_tilted_mesh_cut, check_multipatch_sections

    character(*), parameter :: check_group = 'studio_section_widgets'

contains

    subroutine check_tilted_mesh_cut(ut,ti,directory)
        use forcad_studio_viewport_mesh,only: prepare_mesh_display,project_visible_meshes,projected_mesh_part
        use forcad_studio_state,only: mesh_exterior,mesh_lattice
        type(unit_tests),intent(inout) :: ut
        integer,intent(inout) :: ti
        character(*),intent(in) :: directory
        type(studio_t),target :: state
        type(mesh_source_t) :: source
        type(mesh_publication_t) :: published
        type(frame_t) :: f
        character(:),allocatable :: error
        real(rk) :: x,y,point(3)
        integer :: kind,id,copy,mesh,part,cell,face
        logical :: ok
        type(QImage) :: image
        type(QPainter) :: painter
        type(QColor) :: fill(3),edge(3)
        type(projected_mesh_part),allocatable :: parts(:)
        type(camera_t) :: camera
        real(rk) :: u,v
        integer :: mode
        call initialize_state(state)
        call reset_project_document(state%document,.false.)
        call state%document%set_directory(directory)
        call f%define([3.0_rk,4.0_rk,5.0_rk],[1.0_rk,0.0_rk,1.0_rk],[-1.0_rk,0.0_rk,1.0_rk],ok)
        ok=state%document%frames%append('Fixture',f)
        if (.not. require_result(ut, ti, check_group, 'Tilted fixture frame', &
            ok)) return
        call construct_studio_primitive(box_shape,'Fixture',[0.0_rk,0.0_rk,0.0_rk],[2.0_rk,2.0_rk,2.0_rk],kind,id,error, &
            state%document%patches,frame=f)
        if (setup_failed(ut, ti, check_group, error)) return
        call construct_studio_primitive(box_shape,'Offset fixture',[0,0,3]*1.0_rk,[2,2,2]*1.0_rk,kind,copy,error, &
            state%document%patches,frame=f)
        if (setup_failed(ut, ti, check_group, error)) return

        source=read_document_mesh_source(state%document,3,id,0,0)
        call generate_document_mesh(state%document,source,[2,2,2],.false.,0,published,error)
        if (setup_failed(ut, ti, check_group, error)) return
        state%surface%QtfWidget=QtfWidget()
        call state%surface%resize(800,600)
        state%display%meshes=.true.
        state%section%mode=3
        state%section%exact=.true.
        state%section%distance=0.75_rk
        call look_normal_to_frame(state)
        point=f%point_to_world([0.5_rk,0.5_rk,0.75_rk])
        call live_viewport_point(state,point,x,y)
        call pick_mesh_cell(state,x,y,mesh,part,cell,face)
        ok=mesh==published%id.and.part==1.and.cell==1.and.face==0
        state%section%exact=.false.
        state%section%fraction=0.75_rk
        call pick_mesh_cell(state,x,y,mesh,part,cell,face)
        ok=ok.and.mesh==published%id.and.cell==5.and.face==0
        call ut%test(ti)%check(name='Tilted absolute and relative cuts pick each exposed hex', &
            group=check_group,res=ok,expected=.true.)
        ti=ti+1
        call studio_scene_set_visible(state%document%scene,3,id,.true.,state%document%patches)
        call studio_scene_set_visible(state%document%scene,3,copy,.false.,state%document%patches)
        state%section%mode=0
        call set_grid_plane(state,2)
        call look_normal_to_frame(state)
        call orbit_live_viewport(state,4.0_rk,-3.0_rk)
        point=f%point_to_world([0.5_rk,0.0_rk,0.5_rk])
        call live_viewport_point(state,point,x,y)
        call pick_mesh_cell(state,x,y,mesh,part,cell,face)
        ok=mesh==published%id.and.part==1.and.cell==1.and.face>0
        call pick_scene_patch(state,x,y,kind,copy)
        ok=ok.and.kind==3.and.copy==id
        call ut%test(ti)%check(name='An orbited local XZ view picks the original patch and exact hex',group=check_group,res=ok, &
            expected=.true.)
        ti=ti+1
        state%viewport_quality=quality_settings_t(spacing=1.5_rk,tolerance=0.021875_rk,samples=4)
        state%mesh_view=mesh_exterior
        state%mesh_shaded=.true.
        call prepare_mesh_display(state)
        if (.not. require_result(ut, ti, check_group, 'Tilted mesh camera', &
            prepare_camera(state,camera))) return
        call project_visible_meshes(state,camera,.false.,parts,display=.true.)
        ok=size(parts)==1
        if(ok)ok=parts(1)%exterior.and.size(parts(1)%points,2)==26
        call pick_mesh_cell(state,x,y,mesh,part,cell,face)
        call ut%test(ti)%check(name='Exterior skips the interior vertex and keeps tilted hex picking', &
            group=check_group,res=ok.and.mesh==published%id.and.cell==1.and.face>0,expected=.true.)
        ti=ti+1
        state%mesh_view=mesh_lattice
        call project_visible_meshes(state,camera,.false.,parts,display=.true.)
        ok=.not.parts(1)%exterior.and.size(parts(1)%points,2)==27
        state%mesh_view=mesh_exterior
        state%section%mode=3
        call project_visible_meshes(state,camera,.false.,parts,display=.true.)
        call ut%test(ti)%check(name='Sections and full lattice bypass compact exterior nodes', &
            group=check_group,res=ok.and..not.parts(1)%exterior.and.allocated(parts(1)%section_faces),expected=.true.)
        ti=ti+1
        state%section%mode=0
        associate(piece=>state%document%meshes(published%id))
            piece%content_revision=piece%content_revision+1
            call prepare_mesh_display(state)
            ok=state%display_cache%meshes(published%id)%revision==piece%content_revision
        end associate
        call ut%test(ti)%check(name='Mesh content changes replace the cached exterior', &
            group=check_group,res=ok.and.state%display_cache%mesh_bytes>0,expected=.true.)
        ti=ti+1
        ! Compare a cell interior and its shared edge in all three views.
        call live_viewport_point(state,f%point_to_world([1.0_rk,0.0_rk,0.5_rk]),u,v)
        image=QImage(800,600)
        do mode=1,3
            state%display%geometry=btest(mode,0)
            state%display%meshes=btest(mode,1)
            call image%fill(QColor(0,0,0))
            painter=QPainter(image)
            call paint_live_viewport(painter,state,800.0_rk,600.0_rk,indexed=.true.)
            call painter%end()
            fill(mode)=image%pixelColor(floor(x),floor(y))
            edge(mode)=image%pixelColor(floor(u),floor(v))
        end do
        call image%delete()
        ok=all([fill(3)%r,fill(3)%g,fill(3)%b]==[fill(1)%r,fill(1)%g,fill(1)%b]).and. &
            any([fill(3)%r,fill(3)%g,fill(3)%b]/=[fill(2)%r,fill(2)%g,fill(2)%b]).and. &
            any([edge(3)%r,edge(3)%g,edge(3)%b]/=[edge(1)%r,edge(1)%g,edge(1)%b])
        call ut%test(ti)%check(name='Mesh edges preserve the underlying shaded volume faces', &
            group=check_group,res=ok,expected=.true.)
        ti=ti+1
        call state%surface%delete()
    end subroutine check_tilted_mesh_cut

    subroutine check_multipatch_sections(ut,ti,directory)
        type(unit_tests),intent(inout) :: ut
        integer,intent(inout) :: ti
        character(*),intent(in) :: directory
        type(studio_t),target :: s
        type(frame_t) :: f,plane
        type(multipatch_draft) :: group
        type(mesh_source_t) :: source
        type(mesh_publication_t) :: mesh
        type(QJsonObject) :: result,camera,args,display
        type(QJsonArray) :: values
        type(selection_target_t),allocatable :: targets(:)
        character(:),allocatable :: error
        real(rk) :: x,y,point(3),box(2,2),lasso(2,4),offset,screen(2),corner(2),z
        integer :: kind,id,other,g,side,member,picked,part,cell,face,mode,i
        integer(int64) :: stamp
        logical :: exact,area,ok
        call initialize_state(s)
        call build_ui(s,empty_document=.true.)
        call s%document%set_directory(directory)
        s%document%model_unit=unit_cm
        s%document%display_unit=unit_mm
        call f%define([3,4,5]*1.0_rk,[1,0,1]*1.0_rk,[-1,0,1]*1.0_rk,ok)
        if (.not. require_result(ut, ti, check_group, 'Section frame is available', &
            s%document%frames%append('Tilted block',f))) return
        call construct_studio_primitive(box_shape,'Block',[0,0,0]*1.0_rk,[2,1,1]*1.0_rk,kind,id,error,s%document%patches,frame=f)
        if (setup_failed(ut, ti, check_group, error)) return
        call s%document%patches%split(kind,1,0.5_rk,other,error,patch_id=id)
        if (setup_failed(ut, ti, check_group, error)) return
        group%kind=kind
        group%name='Joined blocks'
        group%members=[id,other]
        group%joins=[multipatch_join(patch_a=id,side_a=2,patch_b=other,side_b=1)]
        g=0
        call save_multipatch(s%document%multipatches,g,group,error,s%document%patches)
        if (setup_failed(ut, ti, check_group, error)) return
        source=read_document_mesh_source(s%document,kind,id,g,0)
        call generate_document_mesh(s%document,source,[2,2,2],.true.,0,mesh,error)
        if (setup_failed(ut, ti, check_group, error)) return
        stamp=document_undo_stamp(s%document)
        associate(button=>s%widgets%viewport_switch)
            call check_result(ut, ti, check_group, 'A new viewport starts with geometry and simple shading', &
                button(1)%isChecked().and..not.button(2)%isChecked().and..not.button(3)%isChecked())
            args=QJsonObject()
            display=QJsonObject()
            result=QJsonObject()
            call display%insert('meshes',.true.)
            call display%insert('render',.true.)
            call args%insert('display',display)
            call set_workspace(s,args,result,error)
            call check_result(ut, ti, check_group, &
                'Assistant layer controls match all three viewport buttons',len(error)==0.and. &
                s%display%geometry.and.s%display%meshes.and.s%display%render.and. &
                button(1)%isChecked().and.button(2)%isChecked().and.button(3)%isChecked())
            call result%delete()
            call display%delete()
            call args%delete()
            call button(1)%click()
            call button(3)%click()
            call check_result(ut, ti, check_group, 'Mesh inspection preserves the mesh eye and edit history', &
                .not.s%display%geometry.and.s%display%meshes.and..not.s%display%render.and. &
                s%document%meshes(mesh%id)%visible.and.document_undo_stamp(s%document)==stamp)
        end associate
        call s%surface%resize(960,720)
        call set_camera_reference(s,.true.)
        call frame_workspace_scene(s)
        stamp=document_undo_stamp(s%document)
        call request('{"section_axis":"Z","section_offset":0.5}')
        if (setup_failed(ut, ti, check_group, error)) return
        exact=.true.
        area=.true.
        do side=0,1
            if(side==1)call s%widgets%canvas_mesh%section_flip%click()
            call set_viewport_orientation(s,6+side)
            call frame_workspace_scene(s)
            do member=1,2
                point=f%point_to_world([member-0.75_rk,0.25_rk,0.5_rk])
                call live_viewport_point(s,point,x,y)
                call pick_mesh_cell(s,x,y,picked,part,cell,face)
                exact=exact.and.picked==mesh%id.and.part==member.and.cell==1+4*side.and.face==0
            end do
            call set_viewport_orientation(s,2)
            call frame_workspace_scene(s)
            do i=0,1
                z=0.25_rk+0.5_rk*i
                call live_viewport_point(s,f%point_to_world([0.75_rk,0.0_rk,z]),x,y)
                box(:,1)=[x+3,y-3]
                box(:,2)=[x-3,y+3]
                call collect_viewport_region(s,box,area_box,targets)
                area=area.and.(size(targets)==merge(1,0,i==side))
                lasso=reshape([x-3,y-3,x+4,y-2,x+3,y+3,x-3,y+4],[2,4])
                call collect_viewport_region(s,lasso,area_lasso,targets)
                area=area.and.(size(targets)==merge(1,0,i==side))
            end do
            z=0.5_rk*side
            call live_viewport_point(s,f%point_to_world([0.0_rk,0.0_rk,z]),screen(1),screen(2))
            call live_viewport_point(s,f%point_to_world([2.0_rk,0.0_rk,z+0.5_rk]),corner(1),corner(2))
            box(:,1)=min(screen,corner)-2
            box(:,2)=max(screen,corner)+2
            call collect_viewport_region(s,box,area_box,targets)
            area=area.and.size(targets)==1
            box(1,2)=0.5_rk*(screen(1)+corner(1))
            call collect_viewport_region(s,box,area_box,targets)
            area=area.and.size(targets)==0
        end do
        call check_result(ut, ti, check_group, &
            '5 mm cuts pick native hexes on both sides of tilted patches',exact)
        call check_result(ut, ti, check_group, &
            'Crossing, enclosing and lasso picks respect both cut sides',area)
        call request('{"section_plane":{"point":[0,0,5],"normal":[0,0,2],"working_frame":true,"unit":"mm"},"keep_side":"negative"}')
        if (setup_failed(ut, ti, check_group, error)) return
        camera=result%objectValue('camera')
        values=camera%arrayValue('mesh_section_point')
        point=[(values%doubleAt(i),i=0,2)]
        ok=norm2(point-f%point_to_world([0.0_rk,0.0_rk,0.5_rk]))<1.0e-10_rk
        call values%delete()
        values=camera%arrayValue('mesh_section_normal')
        ok=ok.and.norm2([(values%doubleAt(i),i=0,2)]-f%axes(:,3))<1.0e-10_rk
        call values%delete()
        call camera%delete()
        s%document%frames%active=0
        call mesh_section_position(s,plane,mode,offset)
        ok=ok.and.norm2(plane%origin-point)<1.0e-10_rk
        call check_result(ut, ti, check_group, &
            'Assistant converts the local mm point to a fixed world plane',ok)
        call request('{"mode":"lattice","section_plane":{"point":[0,0,0],"normal":[0,0,0]}}')
        ok=len(error)>0.and.s%section%mode==5.and.s%mesh_view==0
        call request('{"section_axis":"off","keep_side":"positive"}')
        call check_result(ut, ti, check_group, &
            'Invalid section requests preserve the presentation and cut',ok.and.len(error)>0.and.s%section%mode==5)
        s%document%frames%active=s%document%frames%index_of('Tilted block')
        call request('{"section_axis":"grid","section_offset":0.5}')
        if (setup_failed(ut, ti, check_group, error)) return
        call set_grid_plane(s,2)
        call mesh_section_position(s,plane,mode,offset)
        call check_result(ut, ti, check_group, &
            'Grid cut follows XZ and retains the signed 5 mm offset',norm2(plane%axes(:,3)+f%axes(:,2))<1.0e-10_rk.and. &
            offset==0.5_rk)
        call s%selection%replace(selection_target_t(selection_patch,id,3,item=6,feature=pick_face))
        call s%widgets%canvas_mesh%section_axis%setCurrentIndex(5)
        call mesh_section_position(s,plane,mode,offset)
        call check_result(ut, ti, check_group, &
            'Face cut uses the selected midpoint and outward normal',mode==5.and.offset==0.and. &
            norm2(plane%origin-f%point_to_world([0.5_rk,0.5_rk,1.0_rk]))<1.0e-10_rk.and.norm2(plane%axes(:,3)-f%axes(:, &
            3))<1.0e-10_rk)
        call s%selection%replace(selection_target_t(selection_patch,id,3,item=2,feature=pick_face))
        call request('{"section_axis":"face","keep_side":"negative"}')
        if (setup_failed(ut, ti, check_group, error)) return
        exact=.true.
        do side=0,1
            if(side==1)call request('{"keep_side":"positive"}')
            call set_viewport_orientation(s,5-side)
            call frame_workspace_scene(s)
            point=f%point_to_world([1.0_rk,0.25_rk,0.25_rk])
            call live_viewport_point(s,point,x,y)
            call pick_mesh_cell(s,x,y,picked,part,cell,face)
            exact=exact.and.len(error)==0.and.picked==mesh%id.and.part==1+side.and.cell==2-side.and.face==2-side
        end do
        call check_result(ut, ti, check_group, &
            'Seam cut picks only the retained member and its native face',exact)
        call s%widgets%viewport_switch(2)%click()
        call pick_mesh_cell(s,x,y,picked,part,cell,face)
        call collect_viewport_region(s,box,area_box,targets)
        ok=picked==0.and.size(targets)==0.and.s%document%meshes(mesh%id)%visible
        call s%widgets%viewport_switch(2)%click()
        call s%widgets%viewport_switch(3)%click()
        call pick_mesh_cell(s,x,y,picked,part,cell,face)
        call check_result(ut, ti, check_group, &
            'Hidden layers skip picks and Render restores native cell hits', &
            ok.and.picked==mesh%id.and.part==2.and.cell==1.and.face==1)
        s%document%meshes(mesh%id)%visible=.false.
        call request('{"section_axis":"off"}')
        call check_result(ut, ti, check_group, &
            'Clear a hidden mesh cut without adding an Undo step',len(error)==0.and.s%section%mode==0.and. &
            document_undo_stamp(s%document)==stamp)
        call result%delete()
        call s%window%delete()
    contains
        subroutine request(json)
            character(*),intent(in) :: json
            type(QJsonDocument) :: doc
            type(QJsonObject) :: args
            doc=QJsonDocument_fromJson(json)
            args=doc%object()
            call result%delete()
            result=QJsonObject()
            call set_mesh_view(s,args,result,error)
            call args%delete()
            call doc%delete()
        end subroutine request
    end subroutine check_multipatch_sections

end module test_studio_section_widgets
