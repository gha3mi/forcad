module test_studio_diagnostics
    use forunittest, only: unit_tests
    use forcad_studio_state, only: studio_t, initialize_state
    use fordebug, only: debug,debug_warning,debug_info
    use forcad_studio_diagnostics, only: record_studio_diagnostic,studio_diagnostic_summary
    use forcad_studio_document, only: reset_document_session
    use forcad_studio_selection, only: selection_target_t, selection_patch, pick_face
    implicit none(type, external)
    private
    integer, parameter, public :: diagnostics_checks = 10
    public :: run_diagnostics_tests

contains

    subroutine run_diagnostics_tests(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti

        type(studio_t) :: first, second
        type(debug) :: issue
        logical :: repeated

        call initialize_state(first)
        call initialize_state(second)
        first%document%show_templates = .false.
        second%document%show_templates = .false.
        call issue%set(code=2055,category='workspace',location='edit_patch',message='First operation failed', &
            suggestion='',severity=debug_warning)
        call record_studio_diagnostic(first,issue)
        call record_studio_diagnostic(first,issue,repeated=repeated)
        call ut%test(ti)%check(name="Repeated warnings retain a usable result and one notification", group="studio_diagnostics", &
            res=repeated.and.first%diagnostic%cause%has_warning().and..not.first%diagnostic%cause%has_error(),expected=.true.)
        ti=ti+1
        call ut%test(ti)%check(name="A second document starts without a diagnostic", group="studio_diagnostics", &
            res=studio_diagnostic_summary(second)=='', expected=.true.)
        ti = ti + 1
        call issue%set(code=2033,category='workspace',location='mesh',message='Other operation failed',suggestion='', &
            severity=debug_info)
        call record_studio_diagnostic(second,issue)
        call ut%test(ti)%check(name="Information is nonfatal and formatted without terminal escapes", group="studio_diagnostics", &
            res=issue%has_info().and..not.issue%has_error().and.index(issue%format(),achar(27))==0,expected=.true.)
        ti=ti+1
        call ut%test(ti)%check(name="Documents retain their own diagnostics", group="studio_diagnostics", &
            res=studio_diagnostic_summary(first)=='First operation failed', expected=.true.)
        ti = ti + 1
        call issue%reset()
        call record_studio_diagnostic(first,issue,operation='measure')
        call ut%test(ti)%check(name="An unrelated success preserves the edit warning", group="studio_diagnostics", &
            res=first%diagnostic%cause%has_warning(),expected=.true.)
        ti=ti+1
        call second%selection%replace(selection_target_t(selection_patch,1,3,item=1,feature=pick_face))
        call issue%set(code=2033,category='workspace',location='mesh',message='Other operation failed',suggestion='', &
            severity=debug_info)
        call record_studio_diagnostic(second,issue)
        call second%selection%replace(selection_target_t(selection_patch,1,3,item=2,feature=pick_face))
        call ut%test(ti)%check(name="Changing faces on one patch hides the earlier issue", group="studio_diagnostics", &
            res=studio_diagnostic_summary(second)=='',expected=.true.)
        ti=ti+1
        call second%selection%replace(selection_target_t(selection_patch,1,3,item=1,feature=pick_face))
        first%entity_kind = 1
        first%document%show_templates = .true.
        call first%document%patches%set_active(1, 1)
        call first%document%patches%read_scene(1, first%live_scene)
        call ut%test(ti)%check(name="Changing target clears the prior message", group="studio_diagnostics", &
            res=studio_diagnostic_summary(first)=='', expected=.true.)
        ti = ti + 1
        allocate(first%live_probe%diagnostic)
        call first%live_probe%diagnostic%set(code=2095,category='workspace',location='catalog_read_info', &
            message='Probe warning',suggestion='',severity=debug_warning)
        call issue%set(code=2055,category='workspace',location='edit_patch',message='Patch warning', &
            suggestion='',severity=debug_warning)
        call record_studio_diagnostic(first,issue,detail='Patch'//achar(0)//'warning')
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
    end subroutine run_diagnostics_tests

end module test_studio_diagnostics
