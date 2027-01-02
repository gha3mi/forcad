module test_studio_pattern_edits
    use test_studio_checks, only: check_result, setup_failed, fail_case
    use fordebug, only: debug
    use forcad_core, only: volume_t => volume, rk, pattern_t => pattern
    use forcad_studio_edit_history, only: document_undo_result_t, undo_document_edit, redo_document_edit, &
        document_undo_stamp
    use forunittest, only: unit_tests
    use forcad_studio_core_primitives, only: box_shape, line_shape
    use forcad_studio_construction, only: construct_studio_primitive
    use forcad_studio_document, only: studio_document_t
    use forcad_studio_project_file, only: reset_project_document, save_project_document, open_project_document
    use forcad_studio_selection, only: selection_target_t, selection_assembly, selection_patch
    use forcad_studio_patch_groups, only: count_multipatches
    use, intrinsic :: iso_fortran_env, only: int64
    use forcad_studio_patterns, only: pattern_geometry, mirror_copy, linear_pattern, circular_pattern, &
        prepare_pattern_draft, publish_pattern_draft, pattern_full
    use forcad_studio_create_draft, only: construction_draft
    use forcad_studio_units, only: unit_mm
    implicit none(type, external)
    private

    public :: check_geometry_patterns, check_linked_patterns

    character(*), parameter :: check_group = 'studio_pattern_edits'

contains

    subroutine check_geometry_patterns(ut, ti, document, kind, left, first, second)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        type(studio_document_t), intent(inout) :: document
        integer, intent(in) :: kind, left, first, second
        character(:), allocatable :: error
        type(document_undo_result_t) :: undone
        type(pattern_t) :: request
        type(selection_target_t),allocatable :: added(:)
        type(selection_target_t) :: target
        class(*),allocatable :: shape,original
        real(rk) :: xyz(3),expected(3),uv(3),lo(3),hi(3),a(3),b(3),c(3),det
        integer(int64) :: before
        integer :: i,d,mode,id,ngroups,npatch
        call check_shared_pattern_sources(ut, ti, document, kind, left, first, second)
        before=document_undo_stamp(document)
        ngroups=count_multipatches(document%multipatches)
        npatch=document%patches%patch_count(kind)
        do mode=mirror_copy,circular_pattern
            request=pattern_t(mode=mode)
            request%direction=[1.0_rk,0.0_rk,0.0_rk]
            request%origin=[0.25_rk,0.0_rk,0.0_rk]
            if(mode/=mirror_copy)request%copies=2
            if(mode==circular_pattern)then
                request%direction=[0.0_rk,0.0_rk,1.0_rk]
                request%rotation=acos(-1.0_rk)/2
            end if
            target=selection_target_t(selection_assembly,first)
            call pattern_geometry(document,target,request,added,error)
            if (setup_failed(ut, ti, check_group, error)) return
            call check_result(ut, ti, check_group, 'Pattern copy count', size(added)==request%copies)
            do i=1,size(added)
                associate(entry=>document%multipatches%groups(added(i)%id))
                    call check_result(ut, ti, check_group, &
                        'Pattern preserves the native join', entry%validation%valid .and. entry%validation%connections==1)
                    id=entry%definition%members(1)
                end associate
                call document%patches%copy_geometry(kind,left,original)
                call document%patches%copy_geometry(kind,id,shape)
                select type(volume=>shape)
                type is(volume_t)
                    do d=1,3
                        lo(d)=volume%knots(d,volume%degree(d)+1)
                        hi(d)=volume%knots(d,volume%control_count(d)+1)
                    end do
                    uv=lo+(hi-lo)*[0.25_rk,0.35_rk,0.15_rk]
                    xyz=volume%evaluate(uv)
                    select type(source_volume=>original)
                    type is(volume_t)
                        if(mode==mirror_copy)then
                            expected=source_volume%evaluate(hi+lo-uv)
                        else
                            expected=source_volume%evaluate(uv)
                        end if
                    end select
                    select case(mode)
                    case(mirror_copy)
                        expected(1)=0.5_rk-expected(1)
                        a=volume%evaluate(uv,order=[1,0,0])
                        b=volume%evaluate(uv,order=[0,1,0])
                        c=volume%evaluate(uv,order=[0,0,1])
                        det=a(1)*(b(2)*c(3)-b(3)*c(2))-a(2)*(b(1)*c(3)-b(3)*c(1))+a(3)*(b(1)*c(2)-b(2)*c(1))
                        call check_result(ut, ti, check_group, 'Reflected volume keeps positive orientation', det>0)
                    case(linear_pattern)
                        expected(1)=expected(1)+i
                    case(circular_pattern)
                        if(i==1)then
                            expected(1:2)=[0.25_rk-expected(2),expected(1)-0.25_rk]
                        else
                            expected(1:2)=[0.5_rk-expected(1),-expected(2)]
                        end if
                    case default
                        call fail_case(ut, ti, check_group, 'Unexpected pattern mode')
                        return
                    end select
                    call check_result(ut, ti, check_group, 'Pattern places each copy correctly', norm2(xyz-expected)<=1.0e-9_rk)
                class default
                    call fail_case(ut, ti, check_group, 'Pattern lost volume geometry')
                    return
                end select
            end do
            call undo_document_edit(document,undone)
            call check_result(ut, ti, check_group, 'Pattern must undo once', &
                undone%changed .and. document%patches%patch_count(kind)==npatch .and. &
                count_multipatches(document%multipatches)==ngroups .and. document_undo_stamp(document)==before)
            call check_result(ut, ti, check_group, 'Pattern redo', redo_document_edit(document))
            call check_result(ut, ti, check_group, &
                'Pattern redo restores joins', count_multipatches(document%multipatches)==ngroups+request%copies)
            call undo_document_edit(document,undone)
        end do
        request=pattern_t(mode=mirror_copy,direction=[0.0_rk,0.0_rk,0.0_rk])
        call pattern_geometry(document,selection_target_t(selection_patch,left,kind),request,added,error)
        call check_result(ut, ti, check_group, &
            'Invalid mirror preserves the document', len(error)>0 .and. document_undo_stamp(document)==before)
    end subroutine check_geometry_patterns

    subroutine check_shared_pattern_sources(ut, ti, document, kind, left, first, second)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        type(studio_document_t), intent(inout) :: document
        integer, intent(in) :: kind, left, first, second
        character(:), allocatable :: error
        type(document_undo_result_t) :: undone
        type(debug) :: issue
        integer :: failed_copy
        type(construction_draft),allocatable :: draft,stale
        type(pattern_t) :: request
        type(selection_target_t) :: targets(5)
        type(selection_target_t),allocatable :: added(:)
        integer :: line_rank,line_id,volumes,assemblies,i
        integer(int64) :: before
        request=pattern_t(mode=circular_pattern,copies=7,direction=[1.0_rk,-1.0_rk,2.0_rk],spacing=pattern_full)
        call construct_studio_primitive(line_shape,'Pattern line',[1.0_rk,2.0_rk,3.0_rk],[2.0_rk,3.0_rk,3.0_rk], &
            line_rank,line_id,error,catalog=document%patches)
        if (setup_failed(ut, ti, check_group, error)) return
        before=document_undo_stamp(document)
        volumes=document%patches%patch_count(kind)
        assemblies=count_multipatches(document%multipatches)
        targets=[selection_target_t(selection_patch,line_id,line_rank),selection_target_t(selection_assembly,first), &
            selection_target_t(selection_assembly,second),selection_target_t(selection_patch,left,kind), &
            selection_target_t(selection_assembly,first)]
        call prepare_pattern_draft(document,targets,pattern_t(mode=circular_pattern,copies=4, &
            direction=[1,-1,2],rotation=-2*acos(-1.0_rk)/3),draft,error,issue,failed_copy)
        call check_result(ut, ti, check_group, 'A repeated intermediate position rejects the whole pattern', &
            issue%get_code()==1291.and.failed_copy==3.and..not.allocated(draft).and.document_undo_stamp(document)==before)
        call pattern_geometry(document,targets,pattern_t(mode=linear_pattern,copies=huge(1)-1),added,error,issue,failed_copy)
        call check_result(ut, ti, check_group, 'Reject an oversized pattern before allocating the patch arrays', &
            issue%get_code()==2020.and.failed_copy==0.and..not.allocated(added).and.document_undo_stamp(document)==before)
        call prepare_pattern_draft(document,targets,request,draft,error,issue,failed_copy)
        if (setup_failed(ut, ti, check_group, error)) return
        call check_result(ut, ti, check_group, &
            'Pattern correction clears the error and the failed copy index',issue%ok.and.failed_copy==0)
        call check_result(ut, ti, check_group, &
            'Pattern review deduplicates selections and shared members', &
            document_undo_stamp(document)==before .and. size(draft%patches)==21 .and. draft%pattern%source_count==3)
        call prepare_pattern_draft(document,targets,request,stale,error)
        if (setup_failed(ut, ti, check_group, error)) return
        call publish_pattern_draft(document,draft,added,error)
        if (setup_failed(ut, ti, check_group, error)) return
        call check_result(ut, ti, check_group, 'Whole-circle mixed-source publication', &
            size(added)==21 .and. document%patches%patch_count(kind)==volumes+14 .and. &
            count_multipatches(document%multipatches)==assemblies+14)
        do i=assemblies+1,assemblies+14,2
            call check_result(ut, ti, check_group, 'Pattern shares member geometry', &
                .not.any(document%multipatches%groups(i)%definition%members/=document%multipatches%groups(i+1)%definition%members))
        end do
        call publish_pattern_draft(document,stale,added,error,issue)
        call check_result(ut, ti, check_group, &
            'Reject a stale pattern preview', issue%get_code()==2021.and.issue%get_category()=='workspace')
        call undo_document_edit(document,undone)
        call check_result(ut, ti, check_group, 'Mixed pattern Undo', &
            document_undo_stamp(document)==before .and. count_multipatches(document%multipatches)==assemblies .and. &
            document%patches%patch_count(line_rank)==line_id .and. document%patches%patch_count(kind)==volumes)
        stale%pattern%document_revision=stale%pattern%document_revision+1
        call publish_pattern_draft(document,stale,added,error,issue)
        call check_result(ut, ti, check_group, 'A matching Undo stamp cannot authorize a different document', &
            issue%get_code()==2021.and.document_undo_stamp(document)==before)
        call check_result(ut, ti, check_group, 'Mixed pattern Redo', redo_document_edit(document))
        call check_result(ut, ti, check_group, 'Mixed pattern redo restores the source objects', &
            document%patches%patch_count(line_rank)==line_id+7 .and. &
            count_multipatches(document%multipatches)==assemblies+14)
        call undo_document_edit(document,undone)
        targets(5)=selection_target_t(selection_patch,volumes+1,kind)
        call pattern_geometry(document,targets,request,added,error)
        call check_result(ut, ti, check_group, 'Missing sources prevent partial publication', &
            len(error)>0 .and. document_undo_stamp(document)==before)
        call undo_document_edit(document,undone)
    end subroutine check_shared_pattern_sources

    subroutine check_linked_patterns(ut, ti, output_dir)
        use forcad_studio_dimensions,only: dimension_edit,resolve_fields
        use forcad_studio_parametric,only: create_design_patch,manage_parameter
        use forcad_studio_fortran_export,only: export_project_fortran
        use forcad_studio_patterns,only: pattern_parameter_value
        use forcad_studio_scene,only: refresh_studio_scene
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        character(*), intent(in) :: output_dir
        character(:), allocatable :: error
        type(document_undo_result_t) :: undone

        type(studio_document_t) :: project,loaded
        type(dimension_edit) :: box
        type(selection_target_t) :: targets(1)
        type(selection_target_t),allocatable :: added(:)
        type(pattern_t) :: request
        class(*),allocatable :: geom
        integer :: pitch,turn,seed
        integer(int64) :: before
        real(rk) :: values(3),amount,xyz(3)
        logical :: changed

        call reset_project_document(project,.false.)
        call project%set_directory(output_dir)
        project%model_unit=unit_mm
        box%shape=box_shape
        box%kind=3
        seed=project%patches%patch_count(3)+1
        box%variant=seed
        box%placement%origin(1)=10
        call resolve_fields(project%patches%design,unit_mm,3,seed,[character(6)::'Width','Depth','Height'], &
            [character(8)::'2','3','1'],unit_mm,box%fields,values,error)
        if (setup_failed(ut, ti, check_group, error)) return
        call create_design_patch(project%patches,box,'Seed',error)
        if (setup_failed(ut, ti, check_group, error)) return
        call refresh_studio_scene(project%scene,project%patches)
        pitch=0
        turn=0
        call manage_parameter(project,'create',pitch,'Pitch','5','length',unit_mm,changed,error)
        if (setup_failed(ut, ti, check_group, error)) return
        call manage_parameter(project,'create',turn,'Turn','90','angle',unit_mm,changed,error)
        if (setup_failed(ut, ti, check_group, error)) return
        call pattern_parameter_value(project,'=Turn',.false.,amount,error)
        call check_result(ut, ti, check_group, 'Spacing requires a Length parameter',len(error)>0)
        call pattern_parameter_value(project,'=Pitch',.false.,amount,error)
        if (setup_failed(ut, ti, check_group, error)) return
        targets(1)=selection_target_t(selection_patch,seed,3)
        request=pattern_t(mode=linear_pattern,copies=2,direction=[0.0_rk,amount,0.0_rk])
        before=document_undo_stamp(project)
        call pattern_geometry(project,targets,request,added,error,parameter='Pitch')
        if (setup_failed(ut, ti, check_group, error)) return
        call check_result(ut, ti, check_group, &
            'Two linear instances are linked to the design',project%patches%linked_feature(3,seed+1)>0.and. &
            project%patches%linked_feature(3,seed+2)>0)
        call undo_document_edit(project,undone)
        call check_result(ut, ti, check_group, 'Undo removes both instances and the pattern together',undone%changed.and. &
            project%patches%patch_count(3)==seed.and.document_undo_stamp(project)==before)
        call check_result(ut, ti, check_group, 'Redo replays the linked pattern',redo_document_edit(project))
        call manage_parameter(project,'set',pitch,'','7','length',unit_mm,changed,error)
        if (setup_failed(ut, ti, check_group, error)) return
        call project%patches%copy_geometry(3,seed+2,geom)
        select type(geom)
        type is(volume_t)
            xyz=geom%evaluate([0.0_rk,0.0_rk,0.0_rk])
        class default
            call fail_case(ut, ti, check_group, 'Missing linear pattern copy')
            return
        end select
        call check_result(ut, ti, check_group, &
            'Changing pitch moves the second copy by two steps',maxval(abs(xyz-[10,14,0]))<1.0e-10_rk)

        request=pattern_t(mode=circular_pattern,copies=1,direction=[0.0_rk,0.0_rk,1.0_rk],rotation=acos(-1.0_rk)/2)
        call pattern_geometry(project,targets,request,added,error,parameter='Turn')
        if (setup_failed(ut, ti, check_group, error)) return
        call save_project_document(project,output_dir//'linked-pattern.fcad',error)
        if (setup_failed(ut, ti, check_group, error)) return
        call open_project_document(loaded,output_dir//'linked-pattern.fcad',error)
        if (setup_failed(ut, ti, check_group, error)) return
        call check_result(ut, ti, check_group, &
            'Pattern links survive reopening',loaded%patches%linked_feature(3,seed+2)>0.and.loaded%patches%linked_feature(3, &
            seed+3)>0)
        call export_project_fortran(loaded,output_dir//'linked-pattern.f90',error)
        if (setup_failed(ut, ti, check_group, error)) return
        turn=loaded%patches%design%model%id('Turn')
        call manage_parameter(loaded,'set',turn,'','180','angle',unit_mm,changed,error)
        if (setup_failed(ut, ti, check_group, error)) return
        call loaded%patches%copy_geometry(3,seed+3,geom)
        select type(geom)
        type is(volume_t)
            xyz=geom%evaluate([0.0_rk,0.0_rk,0.0_rk])
        class default
            call fail_case(ut, ti, check_group, 'Missing circular pattern copy')
            return
        end select
        call check_result(ut, ti, check_group, &
            'Changing the linked angle rotates about the chosen axis',changed.and.maxval(abs(xyz-[-10,0,0]))<1.0e-10_rk)
        call project%clear_history()
        call loaded%clear_history()
    end subroutine check_linked_patterns

end module test_studio_pattern_edits
