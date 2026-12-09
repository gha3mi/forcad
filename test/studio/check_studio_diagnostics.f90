module forcad_test_studio_diagnostics
    use forunittest, only: unit_tests
    use studio_state, only: studio_t
    use studio_diagnostics, only: record_studio_diagnostic, studio_diagnostic_summary
    use studio_single_patch, only: set_active_patch, read_single_patch_scene
    use studio_document, only: reset_document_session
    implicit none
    private
    public :: run_studio_diagnostics_tests

contains

    subroutine run_studio_diagnostics_tests(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti

        type(studio_t) :: first, second

        first%document%show_templates = .false.
        second%document%show_templates = .false.
        call record_studio_diagnostic(first,'First operation failed')
        call ut%test(ti)%check(name="A second document starts without a diagnostic", group="studio_diagnostics", &
            res=studio_diagnostic_summary(second)=='', expected=.true.)
        ti = ti + 1
        call record_studio_diagnostic(second,'Other operation failed')
        call ut%test(ti)%check(name="Documents retain their own diagnostics", group="studio_diagnostics", &
            res=studio_diagnostic_summary(first)=='First operation failed', expected=.true.)
        ti = ti + 1
        first%entity_kind = 1
        first%document%show_templates = .true.
        call set_active_patch(1, 1, catalog=first%document%patches)
        call read_single_patch_scene(1, first%live_scene, catalog=first%document%patches)
        call ut%test(ti)%check(name="Changing target clears the prior message", group="studio_diagnostics", &
            res=studio_diagnostic_summary(first)=='', expected=.true.)
        ti = ti + 1
        first%live_probe%diagnostic = 'Probe warning'
        call record_studio_diagnostic(first,'Patch'//achar(0)//'warning')
        call ut%test(ti)%check(name="Probe and sanitized operation messages appear together", group="studio_diagnostics", &
            res=studio_diagnostic_summary(first)=='Probe warning'//new_line('a')//'Patch warning', expected=.true.)
        ti = ti + 1
        call reset_document_session(first%document)
        call ut%test(ti)%check(name="Replacing a document invalidates stale operation errors", group="studio_diagnostics", &
            res=studio_diagnostic_summary(first)=='Probe warning', expected=.true.)
        ti = ti + 1
        call ut%test(ti)%check(name="The other workspace still has its diagnostic", group="studio_diagnostics", &
            res=studio_diagnostic_summary(second)=='Other operation failed', expected=.true.)
        ti = ti + 1
        call check_project_problem_pages(ut,ti)
        call check_dependency_order(ut,ti)
    end subroutine run_studio_diagnostics_tests

    subroutine check_dependency_order(ut,ti)
        use studio_patch_dependencies, only: order_affected_patches
        type(unit_tests),intent(inout) :: ut
        integer,intent(inout) :: ti
        integer,allocatable :: order(:)
        integer,parameter :: source(6)=[4,4,3,2,6,7],target(6)=[3,2,1,1,7,6]
        logical :: ready,same

        call order_affected_patches(7,source,target,[4,4],order,ready)
        same=.false.
        if(size(order)==4)same=all(order==[4,3,2,1])
        call ut%test(ti)%check(name='Dependency scheduling orders only the affected diamond, not an unrelated cycle', &
            group='studio_diagnostics',res=ready.and.same,expected=.true.)
        ti=ti+1
        call order_affected_patches(7,source,target,[6],order,ready)
        call ut%test(ti)%check(name='An affected cycle produces no stage order',group='studio_diagnostics', &
            res=.not.ready.and.size(order)==0,expected=.true.)
        ti=ti+1
    end subroutine check_dependency_order

    subroutine check_project_problem_pages(ut,ti)
        use qt, only: QJsonObject,QJsonArray
        use studio_problem_scan, only: scan_studio_problems,studio_problem_t
        use studio_mcp_inspection, only: inspect_problems
        use studio_selection, only: selection_mesh
        type(unit_tests),intent(inout) :: ut
        integer,intent(inout) :: ti
        type(studio_t) :: s
        type(studio_problem_t) :: rows(1)
        type(QJsonObject) :: args,result,row
        type(QJsonArray) :: page
        integer :: total,used
        logical :: ready,same
        character(:),allocatable :: error

        s%document%show_templates=.false.
        call scan_studio_problems(s%document,0,rows,total,used)
        ready=total==0.and.used==0
        allocate(s%document%meshes(2))
        s%document%meshes(1)%name='First mesh'
        s%document%meshes(2)%name='Second mesh'
        call scan_studio_problems(s%document,1,rows,total,used)
        ready=ready.and.total==2.and.used==1
        if(ready)ready=rows(1)%target%category==selection_mesh.and.rows(1)%target%id==2.and.rows(1)%code=='mesh_stale'
        call ut%test(ti)%check(name='Project problem scan pages stale meshes without rebuilding',group='studio_diagnostics', &
            res=ready,expected=.true.)
        ti=ti+1

        args=QJsonObject()
        result=QJsonObject()
        call args%insert('limit',1)
        call inspect_problems(s,args,result,error)
        call args%insert('report_revision',result%stringValue('report_revision',''))
        call result%delete()
        result=QJsonObject()
        call args%insert('offset',1)
        call inspect_problems(s,args,result,error)
        same=.false.
        if(len(error)==0)then
            page=result%arrayValue('problems')
            if(page%size()==1)then
                row=page%objectAt(0)
                same=row%intValue('id')==rows(1)%target%id.and.row%stringValue('kind')=='mesh'.and. &
                    row%stringValue('code')==rows(1)%code.and..not.result%boolValue('has_more',.true.)
                call row%delete()
            end if
            call page%delete()
        end if
        call ut%test(ti)%check(name='Assistant reports the same project issue and target',group='studio_diagnostics', &
            res=same,expected=.true.)
        ti=ti+1
        s%document%meshes(1)%name='Changed in the meanwhile'
        call result%delete()
        result=QJsonObject()
        call inspect_problems(s,args,result,error)
        call ut%test(ti)%check(name='Assistant rejects a changed problem list between pages',group='studio_diagnostics', &
            res=len(error)>0,expected=.true.)
        ti=ti+1
        call args%delete()
        call result%delete()
    end subroutine check_project_problem_pages

end module forcad_test_studio_diagnostics
