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
    end subroutine run_studio_diagnostics_tests

end module forcad_test_studio_diagnostics
