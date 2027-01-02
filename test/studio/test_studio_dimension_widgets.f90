module test_studio_dimension_widgets
    use test_studio_checks, only: check_result, require_result, setup_failed
    use forcad_studio_commands, only: undo_patch_command, deform_command, primitive_command, redo_patch_command, &
        fit_scene_command, construction_command, inspect_design_command, loft_command
    use forcad_studio_state, only: studio_t
    use qt, only: QLineEdit, QApplication_processEvents, QEvent_MouseButtonPress, QEvent_MouseMove, &
        QEvent_MouseButtonRelease, Qt_LeftButton, Qt_NoButton, Qt_Key_Return, QJsonObject, QPoint, &
        QEvent_MouseButtonDblClick, QRect, QJsonDocument, QJsonDocument_fromJson, QTableWidgetItem, QHeaderView
    use forcad_studio_edit_history, only: document_undo_stamp
    use forcad_studio_patch, only: single_patch_controls
    use forcad_studio_document, only: studio_document_t
    use forcad_studio_ui, only: invoke_command
    use forunittest, only: unit_tests
    use, intrinsic :: iso_fortran_env, only: int64
    use forcad_studio_canvas_create, only: finish_canvas_construction, construction_click
    use forcad_studio_units, only: unit_mm
    use forcad_studio_operations, only: execute_operation
    use forcad_core, only: rk, frame_t => frame, volume_t => volume
    use forcad_studio_core_primitives, only: rectangle_shape, box_shape, circle_shape
    use forcad_studio_core_create, only: extrude_operation
    use forcad_studio_project_tree, only: scene_feature_row
    use forcad_studio_project_file, only: save_project_document
    use test_studio_widget_fixtures, only: send_key, select_patch, send_mouse
    implicit none(type, external)
    private

    public :: check_linked_dimensions, inline_rectangle, inline_sections, check_exact_box

    character(*), parameter :: check_group = 'studio_dimension_widgets'
    real(rk), parameter :: tol = 1.0e-8_rk

contains

    subroutine check_linked_dimensions(ut, ti, w, directory, f)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        type(studio_t), target, intent(inout) :: w
        character(*), intent(in) :: directory
        type(frame_t), intent(in) :: f
        real(rk) :: lo(3), hi(3)
        type(single_patch_controls) :: controls
        integer(int64) :: before,created,edited,unrelated,prior
        type(QHeaderView) :: rows
        type(QTableWidgetItem) :: cell
        type(QLineEdit) :: field
        type(QRect) :: rect
        type(QPoint) :: center
        real(rk) :: pos(2)
        integer :: i,row
        real(rk) :: xyz(3)
        integer :: profile,solid,width,length,circle
        logical :: ok

        before=document_undo_stamp(w%document)
        call invoke_command(w,primitive_command+circle_shape)
        call w%tool%dimension_input(1)%setText('Radius = 1 mm + 2 mm')
        call finish_canvas_construction(w)
        circle=w%live_scene%variant
        unrelated=w%document%patches%patch_revision(1,circle)
        call invoke_command(w,primitive_command+rectangle_shape)
        associate(t=>w%tool)
            call t%dimension_input(1)%setText('Radius = 20 mm')
            call check_result(ut, ti, check_group, &
                'A duplicate parameter does not overwrite the first feature',.not.t%ready.and.unrelated>0)
            call t%dimension_input(1)%setText('Width = 20 mm')
            call t%dimension_input(2)%setText('Length = 2*Width')
            ok=t%ready
            call send_key(t%dimension_input(2),Qt_Key_Return)
        end associate
        profile=w%live_scene%variant
        associate(c=>w%document%patches,v=>w%parameters)
            if (.not. require_result(ut, ti, check_group, 'Verify a linked rectangle', &
                c%linked_feature(2,profile) /= 0)) return
            width=c%design%model%id('Width')
            length=c%design%model%id('Length')
            call w%inspector%edit_parameters%click()
            call QApplication_processEvents()
            rows=v%table%verticalHeader()
            call check_result(ut, ti, check_group, 'Live expressions create a tilted rectangle in display units', &
                ok.and.width>0.and.length>0.and.v%feature==c%linked_feature(2,profile))
            call check_result(ut, ti, check_group, 'Edit parameters hides unrelated drivers and allows edits', &
                v%page%isVisible().and.rows%isSectionHidden(0).and..not.rows%isSectionHidden(1).and..not.v%quantity%isVisible())
            row=findloc(v%ids,length,dim=1)-1
            call v%table%setCurrentCell(row,1)
            cell=v%table%item(row,1)
            ok=cell%text()=='2*Width'
            cell=v%table%item(row,2)
            call check_result(ut, ti, check_group, 'Shared editor identifies references and their drivers', &
                ok.and.index(v%caption%text(),'Derived')>0.and.cell%text()=='40 mm'.and. &
                index(v%detail%text(),'Uses Width')>0)
            call v%search%setText('Len')
            call v%scope%setCurrentIndex(2)
            call v%parameters%click()
            call v%inspect%click()
            call v%parameters%click()
            call check_result(ut, ti, check_group, 'Inspector tabs keep search, role, linked feature and selection', &
                v%search%text()=='Len'.and.v%scope%currentIndex()==2.and.v%feature==c%linked_feature(2,profile).and. &
                v%selected==length.and.v%parameters%isChecked().and.rows%isSectionHidden(1))
            call v%show_all%click()
            call check_result(ut, ti, check_group, &
                'Clearing the feature filter keeps the other parameter filters',v%feature==0.and. &
                v%search%text()=='Len'.and.v%scope%currentIndex()==2.and.rows%isSectionHidden(0).and..not.rows%isSectionHidden(row))
            call v%search%clear()
            call v%scope%setCurrentIndex(0)
            call check_result(ut, ti, check_group, &
                'Clearing filters restores unrelated project parameters',.not.rows%isSectionHidden(0))
            call v%inspect%click()
            call select_patch(w, profile,2)
            call invoke_command(w,construction_command+extrude_operation-1)
            prior=document_undo_stamp(w%document)
            call w%tool%value%setText('0')
            call check_result(ut, ti, check_group, 'Zero extrusion reports the Core error without a model change', &
                .not.w%tool%ready.and.w%diagnostic%cause%get_code()==1206.and. &
                w%status%currentMessage()==w%diagnostic%cause%get_message().and.document_undo_stamp(w%document)==prior)
            call w%tool%value%setText('Depth = 5')
            call check_result(ut, ti, check_group, 'Correcting extrusion clears its diagnostic before commit', &
                w%tool%ready.and.w%diagnostic%cause%ok.and.document_undo_stamp(w%document)==prior)
            call finish_canvas_construction(w)
            solid=w%live_scene%variant
            created=document_undo_stamp(w%document)
            if (.not. require_result(ut, ti, check_group, 'Verify a linked extrusion', &
                c%linked_feature(3,solid) /= 0)) return
            call select_patch(w, solid,3)
            associate(tree=>w%widgets%project_browser)
                do i=1,size(tree%rows)
                    if(tree%rows(i)%branch/=scene_feature_row.or.tree%rows(i)%rank/=3.or.tree%rows(i)%id/=solid)cycle
                    call check_result(ut, ti, check_group, &
                        'Selecting geometry leaves the linked feature unhighlighted',.not.tree%rows(i)%item%isSelected())
                    call tree%tree%scrollToItem(tree%rows(i)%item)
                    call QApplication_processEvents()
                    rect=tree%tree%visualItemRect(tree%rows(i)%item)
                    center=rect%center()
                    pos=real([center%x,center%y],rk)
                    call send_mouse(tree%viewport, QEvent_MouseButtonPress,pos,Qt_LeftButton,Qt_LeftButton)
                    call send_mouse(tree%viewport, QEvent_MouseButtonRelease,pos,Qt_LeftButton,Qt_NoButton)
                    call check_result(ut, ti, check_group, &
                        'Picking a feature keeps the highlight on its Scene row',tree%rows(i)%item%isSelected())
                    call send_mouse(tree%viewport, QEvent_MouseButtonDblClick,pos,Qt_LeftButton,Qt_LeftButton)
                    call send_mouse(tree%viewport, QEvent_MouseButtonRelease,pos,Qt_LeftButton,Qt_NoButton)
                    exit
                end do
            end associate
            call check_result(ut, ti, check_group, &
                'Scene shows inherited extrusion dimensions in the same editor', &
                v%feature==c%linked_feature(3,solid).and.v%page%isVisible().and.abs(volume_of(w, solid)-4)<tol)
            call invoke_command(w,inspect_design_command)
            call check_result(ut, ti, check_group, &
                'Model Parameters clears the feature filter',v%feature==0.and..not.rows%isSectionHidden(0))
            call v%inspect%click()
            call w%inspector%edit_parameters%click()
            call check_result(ut, ti, check_group, 'Extrusion inherits rectangle dimensions and adds depth', &
                rows%isSectionHidden(0).and.all(v%inputs([width,length,c%design%model%id('Depth')])))
            row=findloc(v%ids,width,dim=1)-1
            call v%table%setCurrentCell(row,1)
            ok=index(v%detail%text(),'Length')>0
            call v%table%setFocus()
            call QApplication_processEvents()
            call v%table%edit(row,1)
            call QApplication_processEvents()
            call v%table%findChild('studioExpression',field)
            if (.not. require_result(ut, ti, check_group, 'Verify an inline expression editor', &
                .not. field%isNull())) return
            call field%setText('2*')
            call v%fx%setCurrentIndex(1)
            call check_result(ut, ti, check_group, &
                'Functions go into the active table cell without committing it',field%text()=='2*sin()'.and. &
                field%intProperty('cursorPosition')==6.and.document_undo_stamp(w%document)==created)
            call field%setText('30')
            call send_key(field,Qt_Key_Return)
            call QApplication_processEvents()
            cell=v%table%item(row,1)
            edited=document_undo_stamp(w%document)
            call check_result(ut, ti, check_group, 'Editing a driver rebuilds the linked profile and volume together', &
                ok.and.edited/=created.and.abs(volume_of(w, solid)-9)<tol)
            call c%read_controls(3,controls,solid)
            lo=huge(1.0_rk)
            hi=-lo
            do i=1,size(controls%points,2)
                xyz=f%point_to_local(controls%points(:,i))
                lo=min(lo,xyz)
                hi=max(hi,xyz)
            end do
            call check_result(ut, ti, check_group, 'Edited solid measures 30 × 60 × 5 mm on the tilted axes', &
                norm2(hi-lo-[3.0_rk,6.0_rk,0.5_rk])<tol)
            call check_result(ut, ti, check_group, &
                'An unrelated circle keeps its native revision',c%patch_revision(1,circle)==unrelated)
            call cell%setText('10 deg')
            call check_result(ut, ti, check_group, &
                'An angle cannot replace a length',document_undo_stamp(w%document)==edited.and.abs(volume_of(w, solid)-9)<tol)
            call cell%setText('Length')
            call check_result(ut, ti, check_group, 'A cycle preserves geometry and history', &
                document_undo_stamp(w%document)==edited.and.abs(volume_of(w, solid)-9)<tol)
            call cell%setText('30 mm')
            call check_result(ut, ti, check_group, &
                'An unchanged driver creates no history',document_undo_stamp(w%document)==edited)
            call invoke_command(w,undo_patch_command)
            call check_result(ut, ti, check_group, 'One Undo restores both linked patches and their dimensions', &
                document_undo_stamp(w%document)==created.and.abs(volume_of(w, solid)-4)<tol.and.c%linked_feature(3,solid)>0)
            call invoke_command(w,redo_patch_command)
            call check_result(ut, ti, check_group, 'Redo replays the dimension and both native results', &
                abs(volume_of(w, solid)-9)<tol.and.c%linked_feature(3,solid)>0)
            call select_patch(w, solid,3)
            cell=v%table%item(findloc(v%ids,length,dim=1)-1,1)
            call cell%setText('3*Width')
            call check_result(ut, ti, check_group, &
                'Explicitly editing a reference changes its relation',abs(volume_of(w, solid)-13.5_rk)<tol)
            call invoke_command(w,undo_patch_command)
            call check_result(ut, ti, check_group, 'Undo restores the linked expression',abs(volume_of(w, solid)-9)<tol)
            call select_patch(w, solid,3)
            call v%inspect%click()
            call w%inspector%detach_feature%click()
            call check_result(ut, ti, check_group, 'Inspector detaches a solid without changing its volume', &
                c%linked_feature(3,solid)==0.and..not.w%inspector%dimension_card%isVisible().and.abs(volume_of(w, solid)-9)<tol)
            call invoke_command(w,undo_patch_command)
            call check_result(ut, ti, check_group, 'Undo restores the selected solid and its Inspector drivers', &
                c%linked_feature(3,solid)>0.and.w%inspector%dimension_card%isVisible())
            call linked_lattice(ut, ti, w, directory, solid)
            call invoke_command(w,undo_patch_command)
            call invoke_command(w,undo_patch_command)
            call invoke_command(w,undo_patch_command)
            call invoke_command(w,undo_patch_command)
            call check_result(ut, ti, check_group, 'Undoing creation releases the parameter names', &
                document_undo_stamp(w%document)==before.and.c%design%model%feature_count()==0)
        end associate
    end subroutine check_linked_dimensions

    subroutine linked_lattice(ut, ti, w, directory, solid)
        use forcad_studio_viewport_deform, only: linked_lattice_page
        use forcad_studio_units, only: model_length
        use forcad_studio_project_file, only: open_project_document
        use forcad_studio_fortran_export, only: export_project_fortran
        use forcad_studio_parametric, only: edit_dimension
        use forcad_studio_operations, only: execute_operation
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        type(studio_t), target, intent(inout) :: w
        character(*), intent(in) :: directory
        integer,intent(in) :: solid
        type(studio_document_t) :: loaded
        type(single_patch_controls) :: source,original,copy
        type(QJsonDocument) :: json
        type(QJsonObject) :: args,result
        integer(int64) :: before
        character(:),allocatable :: error
        logical :: changed
        integer :: id,lift

        call select_patch(w, solid,3)
        call w%document%patches%read_controls(3,original,solid)
        before=document_undo_stamp(w%document)
        call invoke_command(w,deform_command)
        associate(e=>w%deformation)
            call e%page%setCurrentIndex(linked_lattice_page)
            call e%index%setValue(1)
            call e%mode%setCurrentIndex(1)
            call e%field(3)%setText('Lift = 1 mm')
            call e%field(4)%setText('2 mm')
            call e%linked_copy%click()
            call check_result(ut, ti, check_group, &
                'A lattice weight rejects length units without an edit',allocated(e%draft).and. &
                document_undo_stamp(w%document)==before.and.w%document%patches%design%model%id('Lift')==0)
            call e%field(4)%setText('Tension = 1.5')
            call e%linked_copy%click()
        end associate
        id=solid+1
        if (.not. require_result(ut, ti, check_group, 'Verify a linked lattice output', &
            w%document%patches%linked_feature(3,id) /= 0)) return
        call w%document%patches%read_controls(3,source,solid)
        call w%document%patches%read_controls(3,copy,id)
        call check_result(ut, ti, check_group, &
            'A linked U row changes only the new copy',all(source%points==original%points).and. &
            count(any(abs(copy%points-source%points)>1.0e-10_rk,dim=1))==2)
        call invoke_command(w,undo_patch_command)
        call check_result(ut, ti, check_group, &
            'One Undo removes a linked deformation and its drivers',document_undo_stamp(w%document)==before.and. &
            w%document%patches%patch_count(3)==solid.and.w%document%patches%design%model%id('Lift')==0)
        call invoke_command(w,redo_patch_command)
        call check_result(ut, ti, check_group, &
            'Redo restores a linked deformation',w%document%patches%linked_feature(3,id)>0)
        call save_project_document(w%document,directory//'linked-lattice.fcad',error)
        if (setup_failed(ut, ti, check_group, error)) return
        call open_project_document(loaded,directory//'linked-lattice.fcad',error)
        if (setup_failed(ut, ti, check_group, error)) return
        call export_project_fortran(loaded,directory//'linked-lattice.f90',error)
        if (setup_failed(ut, ti, check_group, error)) return
        lift=loaded%patches%design%model%id('Lift')
        call check_result(ut, ti, check_group, 'Reopening preserves a lattice driver and dimensionless weight',lift>0.and. &
            loaded%patches%design%links(loaded%patches%design%model%id('Tension'))%number)
        call edit_dimension(loaded,lift,'2 mm',unit_mm,changed,error)
        if (setup_failed(ut, ti, check_group, error)) return
        call loaded%patches%read_controls(3,copy,id)
        call check_result(ut, ti, check_group, 'Editing a lattice driver regenerates the offset',changed.and. &
            abs(norm2(copy%points(:,1)-source%points(:,1))-model_length(2.0_rk,loaded%model_unit,unit_mm))<1.0e-9_rk)
        call loaded%clear_history()
        call invoke_command(w,undo_patch_command)
        call select_patch(w, solid,3)
        json=QJsonDocument_fromJson('{"linked_copy":{"handle":1,"offset":[0,0,"Width/30"],"weight":1.5}}')
        args=json%object()
        call execute_operation(w,'deform_selection',args,result)
        call check_result(ut, ti, check_group, &
            'The Assistant can create a driven single-handle copy',result%boolValue('ok').and. &
            result%intValue('linked_copy')==id.and.w%document%patches%linked_feature(3,id)>0)
        call result%delete()
        call args%delete()
        call json%delete()
        call invoke_command(w,undo_patch_command)
    end subroutine linked_lattice

    real(rk) function volume_of(w, id)
        type(studio_t), target, intent(inout) :: w
        integer,intent(in) :: id
        class(*),allocatable :: geometry
        call w%document%patches%copy_geometry(3,id,geometry)
        volume_of=-1
        select type(geometry)
        type is(volume_t)
            call geometry%volume(volume_of)
        end select
    end function volume_of

    subroutine inline_rectangle(ut, ti, w, f)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        type(studio_t), target, intent(inout) :: w
        type(frame_t), intent(in) :: f
        real(rk) :: lo(3), hi(3)
        type(single_patch_controls) :: c
        integer(int64) :: before
        real(rk) :: pos(3)
        integer :: i,panel_top,panel_height
        logical :: ok

        before=document_undo_stamp(w%document)
        call QApplication_processEvents()
        panel_top=w%columns%y()
        panel_height=w%columns%height()
        call invoke_command(w,primitive_command+rectangle_shape)
        associate(t=>w%tool)
            call t%object_name%setText('Side')
            call t%plane%setCurrentIndex(2)
            call t%coordinates(1)%setText('10')
            call t%coordinates(2)%setText('20')
            call t%coordinates(3)%setText('30')
            call t%dimension_input(1)%setText('20')
            call t%dimension_input(2)%setText('40')
            call QApplication_processEvents()
            ok=t%plane%isVisible().and.t%coordinates(3)%isVisible().and.t%dimension_input(2)%isVisible()
            ok=ok.and.w%columns%y()==panel_top.and.w%columns%height()==panel_height
            ok=ok.and.t%bar%height()<=w%tool_strip%height().and.t%identity%x()<t%dimensions%x()
            call t%object_name%setText(' ')
            ok=ok.and..not.t%ready
            call t%object_name%setText('Side')
            call invoke_command(w,fit_scene_command)
            ok=ok.and.t%ready.and.t%bar%isVisible().and.document_undo_stamp(w%document)==before
            call send_key(t%dimension_input(2),Qt_Key_Return)
            call QApplication_processEvents()
            ok=ok.and.w%columns%y()==panel_top.and.w%columns%height()==panel_height
        end associate
        call w%document%patches%read_controls(2,c,w%live_scene%variant)
        if (.not. require_result(ut, ti, check_group, 'Create rectangle inline', &
            c%valid)) return
        lo=huge(1.0_rk)
        hi=-lo
        do i=1,size(c%points,2)
            pos=f%point_to_local(c%points(:,i))
            lo=min(lo,pos)
            hi=max(hi,pos)
        end do
        ok=ok.and.norm2(lo-[1,2,3])<tol.and.norm2(hi-[1,4,7])<tol
        call invoke_command(w,undo_patch_command)
        call check_result(ut, ti, check_group, &
            'Toolbar creates a named YZ rectangle with one Undo',ok.and.document_undo_stamp(w%document)==before)
    end subroutine inline_rectangle

    subroutine inline_sections(ut, ti, w)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        type(studio_t), target, intent(inout) :: w
        integer(int64) :: before
        integer :: first,last
        logical :: ok

        call invoke_command(w,primitive_command+circle_shape)
        call w%tool%dimension_input(1)%setText('20')
        call finish_canvas_construction(w)
        first=w%live_scene%variant
        call invoke_command(w,primitive_command+circle_shape)
        call w%tool%coordinates(3)%setText('30')
        call w%tool%dimension_input(1)%setText('10')
        call finish_canvas_construction(w)
        last=w%live_scene%variant
        before=document_undo_stamp(w%document)
        call select_patch(w, first,1)
        call invoke_command(w,loft_command)
        associate(t=>w%tool)
            call t%remove_source%click()
            ok=size(t%sources)==0.and..not.t%ready
            call t%profile_pick%setCurrentIndex(findloc(t%profile_choices%id,first,dim=1))
            call t%profile_pick%setCurrentIndex(findloc(t%profile_choices%id,last,dim=1))
            call t%degree%setValue(1)
            call t%custom_spacing%setChecked(.true.)
            call t%section_value%setText('2')
            call t%section%setCurrentIndex(0)
            ok=ok.and.size(t%sources)==2.and.t%ready.and.t%section_values(2)==2
            call t%section_value%setText('-')
            ok=ok.and..not.t%ready
            call t%section_value%setText('0')
            ok=ok.and.t%ready.and.document_undo_stamp(w%document)==before
            call finish_canvas_construction(w)
        end associate
        ok=ok.and.w%tool%command==0.and.document_undo_stamp(w%document)/=before
        call invoke_command(w,undo_patch_command)
        call check_result(ut, ti, check_group, &
            'Loft uses named sections and parameters with one Undo',ok.and.document_undo_stamp(w%document)==before)
        call invoke_command(w,undo_patch_command)
        call invoke_command(w,undo_patch_command)
    end subroutine inline_sections

    subroutine check_exact_box(ut, ti, w, f, box, lo, hi)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        type(studio_t), target, intent(inout) :: w
        type(frame_t), intent(in) :: f
        integer, intent(out) :: box
        real(rk), intent(out) :: lo(3), hi(3)
        type(QPoint) :: start
        type(single_patch_controls) :: c
        integer(int64) :: before
        real(rk) :: pos(3)
        integer :: i
        logical :: ok

        before=document_undo_stamp(w%document)
        call invoke_command(w,primitive_command+box_shape)
        call construction_click(w,430.0_rk,370.0_rk)
        call w%tool%dimension_input(1)%setText('20')
        call w%tool%dimension_input(2)%setText('40')
        call w%tool%dimension_input(3)%setText('5,0')
        call QApplication_processEvents()
        start=w%tool%dimension_label(1)%mapToGlobal(QPoint(2,2))
        call send_mouse(w%tool%dimension_label(1), QEvent_MouseButtonPress,real([start%x,start%y],rk),Qt_LeftButton,Qt_LeftButton)
        call send_mouse(w%tool%dimension_label(1), QEvent_MouseMove,real([start%x+12,start%y],rk),Qt_NoButton,Qt_LeftButton)
        call send_mouse(w%tool%dimension_label(1), &
            QEvent_MouseButtonRelease,real([start%x+12,start%y],rk),Qt_LeftButton,Qt_NoButton)
        ok=w%tool%command==0.and.document_undo_stamp(w%document)/=before
        call check_result(ut, ti, check_group, 'Releasing Width finishes the live box',ok)
        call invoke_command(w,undo_patch_command)
        call check_result(ut, ti, check_group, &
            'One Undo restores the scene before dragging Width',document_undo_stamp(w%document)==before)
        call invoke_command(w,primitive_command+box_shape)
        call construction_click(w,430.0_rk,370.0_rk)
        call w%tool%dimension_input(1)%setText('20')
        call w%tool%dimension_input(2)%setText('40')
        call w%tool%dimension_input(3)%setText('5,0')
        ok=w%tool%dimension_count==3.and.w%tool%ready.and.document_undo_stamp(w%document)==before
        call send_key(w%tool%dimension_input(3),Qt_Key_Return)
        box=w%live_scene%variant
        call w%document%patches%read_controls(3,c,box)
        if (.not. require_result(ut, ti, check_group, 'Create exact box', &
            c%valid)) return
        lo=huge(1.0_rk)
        hi=-lo
        do i=1,size(c%points,2)
            pos=f%point_to_local(c%points(:,i))
            lo=min(lo,pos)
            hi=max(hi,pos)
        end do
        call check_result(ut, ti, check_group, &
            'Viewport box measures 20 by 40 by 5 mm along tilted axes',ok.and.norm2(10*(hi-lo)-[20,40,5])<tol)
        call invoke_command(w,undo_patch_command)
        call check_result(ut, ti, check_group, &
            'Entering three dimensions records one edit',document_undo_stamp(w%document)==before)
        call invoke_command(w,redo_patch_command)
    end subroutine check_exact_box

end module test_studio_dimension_widgets
