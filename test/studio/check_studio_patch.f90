module forcad_test_studio_patch
    use forunittest, only: unit_tests
    use forcad, only: rk
    use studio_document, only: studio_document_t
    use studio_single_patch, only: single_patch_info, single_patch_plot, read_single_patch, read_single_patch_plot, &
        add_single_patch, commit_single_patch_interval, commit_single_patch_knot, set_active_patch
    implicit none
    private
    public :: run_studio_patch_tests

contains

    subroutine run_studio_patch_tests(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti

        character(14), parameter :: names(3) = [character(14) :: "Fixture curve", "Fixture sheet", "Fixture solid"]
        type(studio_document_t) :: doc
        type(single_patch_info) :: before, after
        type(single_patch_plot) :: basis
        real(rk), parameter :: probe(3) = [0.25_rk, 0.5_rk, 0.75_rk]
        real(rk) :: partition_error
        logical :: changed
        integer :: rank, id, inserted
        character(:), allocatable :: error

        do rank = 1, 3
            call add_single_patch(rank, 1, trim(names(rank)), id, error, catalog=doc%patches)
            if (len(error)>0) error stop error
            call set_active_patch(rank, id, doc%patches)
            call read_single_patch(rank, probe, rank, before, catalog=doc%patches)
            call ut%test(ti)%check(name="New patch can be probed", group="studio_patch", &
                res=before%valid, expected=.true.)
            ti = ti + 1
            call commit_single_patch_interval(rank, rank, 4.0_rk, 2.0_rk, changed, error, catalog=doc%patches)
            call ut%test(ti)%check(name="Reversed bounds are rejected", group="studio_patch", &
                res=.not.changed .and. len(error)>0, expected=.true.)
            ti = ti + 1
            call commit_single_patch_interval(rank, rank, 2.0_rk, 4.0_rk, changed, error, catalog=doc%patches)
            call ut%test(ti)%check(name="New domain committed", group="studio_patch", &
                res=changed .and. len(error)==0, expected=.true.)
            ti = ti + 1
            call read_single_patch(rank, probe, rank, after, catalog=doc%patches)
            call ut%test(ti)%check(name="Normalized probe maps to the new interval", group="studio_patch", &
                res=after%parameters(rank), expected=2.0_rk+2.0_rk*probe(rank), tol=1.0e-12_rk)
            ti = ti + 1
            call ut%test(ti)%check(name="Domain editing preserves the physical point", group="studio_patch", &
                res=after%point, expected=before%point, tol=1.0e-12_rk)
            ti = ti + 1
            call commit_single_patch_knot(rank, rank, 3.0_rk, 1, .false., inserted, error, catalog=doc%patches)
            call ut%test(ti)%check(name="One interior knot inserted", group="studio_patch", &
                res=inserted, expected=1)
            ti = ti + 1
            call read_single_patch_plot(rank, probe, rank, .false., basis, catalog=doc%patches)
            partition_error = -1.0_rk
            if (basis%valid .and. allocated(basis%values)) partition_error = maxval(abs(sum(basis%values, dim=2)-1.0_rk))
            call ut%test(ti)%check(name="Refined basis forms a partition of unity", group="studio_patch", &
                res=partition_error, expected=0.0_rk, tol=1.0e-12_rk)
            ti = ti + 1
            call commit_single_patch_knot(rank, rank, 3.0_rk, 1, .true., inserted, error, catalog=doc%patches)
            call ut%test(ti)%check(name="Removable inserted knot", group="studio_patch", &
                res=inserted, expected=1)
            ti = ti + 1
        end do
    end subroutine run_studio_patch_tests

end module forcad_test_studio_patch
