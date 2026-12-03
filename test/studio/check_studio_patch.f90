module forcad_test_studio_patch
    use forunittest, only: unit_tests
    use forcad, only: rk
    use qt, only: QJsonObject, QJsonArray
    use studio_mcp_inspection, only: inspect_patch
    use studio_state, only: studio_t
    use studio_single_patch, only: single_patch_info, single_patch_plot, read_single_patch, read_single_patch_plot, &
        single_patch_controls, read_single_patch_controls, &
        add_single_patch, commit_single_patch_interval, commit_single_patch_knot, set_active_patch
    implicit none
    private
    public :: run_studio_patch_tests

contains

    subroutine run_studio_patch_tests(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti

        character(14), parameter :: names(3) = [character(14) :: "Fixture curve", "Fixture sheet", "Fixture solid"]
        type(studio_t) :: studio
        type(QJsonObject) :: args,result,axis,point
        type(QJsonArray) :: axes,knots,position
        character(7), parameter :: ranks(3)=[character(7)::"curve","surface","volume"]
        type(single_patch_info) :: before, after
        type(single_patch_plot) :: basis
        type(single_patch_controls) :: controls
        real(rk), parameter :: probe(3) = [0.25_rk, 0.5_rk, 0.75_rk]
        real(rk) :: partition_error
        logical :: changed
        integer :: rank, id, inserted
        character(:), allocatable :: error

        studio%home_active=.false.
        do rank = 1, 3
            call add_single_patch(rank, 1, trim(names(rank)), id, error, catalog=studio%document%patches)
            if (len(error)>0) error stop error
            call set_active_patch(rank, id, studio%document%patches)
            call read_single_patch(rank, probe, rank, before, catalog=studio%document%patches)
            call ut%test(ti)%check(name="New patch can be probed", group="studio_patch", &
                res=before%valid, expected=.true.)
            ti = ti + 1
            call commit_single_patch_interval(rank, rank, 4.0_rk, 2.0_rk, changed, error, catalog=studio%document%patches)
            call ut%test(ti)%check(name="Reversed bounds are rejected", group="studio_patch", &
                res=.not.changed .and. len(error)>0, expected=.true.)
            ti = ti + 1
            call commit_single_patch_interval(rank, rank, 2.0_rk, 4.0_rk, changed, error, catalog=studio%document%patches)
            call ut%test(ti)%check(name="New domain committed", group="studio_patch", &
                res=changed .and. len(error)==0, expected=.true.)
            ti = ti + 1
            call read_single_patch(rank, probe, rank, after, catalog=studio%document%patches)
            call ut%test(ti)%check(name="Normalized probe maps to the new interval", group="studio_patch", &
                res=after%parameters(rank), expected=2.0_rk+2.0_rk*probe(rank), tol=1.0e-12_rk)
            ti = ti + 1
            call ut%test(ti)%check(name="Domain editing preserves the physical point", group="studio_patch", &
                res=after%point, expected=before%point, tol=1.0e-12_rk)
            ti = ti + 1
            call commit_single_patch_knot(rank, rank, 3.0_rk, 1, .false., inserted, error, catalog=studio%document%patches)
            call ut%test(ti)%check(name="One interior knot inserted", group="studio_patch", &
                res=inserted, expected=1)
            ti = ti + 1
            call read_single_patch_plot(rank, probe, rank, .false., basis, catalog=studio%document%patches)
            partition_error = -1.0_rk
            if (basis%valid .and. allocated(basis%values)) partition_error = maxval(abs(sum(basis%values, dim=2)-1.0_rk))
            call ut%test(ti)%check(name="Refined basis forms a partition of unity", group="studio_patch", &
                res=partition_error, expected=0.0_rk, tol=1.0e-12_rk)
            ti = ti + 1
            args=QJsonObject()
            call args%insert('kind',trim(ranks(rank)))
            call args%insert('id',id)
            result=QJsonObject()
            call inspect_patch(studio,args,result,error)
            axes=result%arrayValue('axes')
            axis=axes%objectAt(rank-1)
            call ut%test(ti)%check(name="Assistant summary reads the edited domain without controls or knots", group="studio_patch", &
                res=len(error)==0.and.axis%doubleValue('min')==2.0_rk.and.axis%doubleValue('max')==4.0_rk.and. &
                axis%intValue('knot_count')>0.and..not.axis%contains('knots').and..not.result%contains('controls'),expected=.true.)
            ti = ti + 1
            call axis%delete()
            call axes%delete()
            call result%delete()
            result=QJsonObject()
            call args%insert('detail','knots')
            call args%insert('knot_offset',1)
            call args%insert('knot_limit',1)
            call inspect_patch(studio,args,result,error)
            axes=result%arrayValue('axes')
            axis=axes%objectAt(rank-1)
            knots=axis%arrayValue('knots')
            call ut%test(ti)%check(name="Assistant returns only the requested knot page", group="studio_patch", &
                res=len(error)==0.and.knots%size()==1.and.axis%intValue('next_knot_offset')==2.and..not.result%contains('controls'), &
                expected=.true.)
            ti = ti + 1
            call knots%delete()
            call axis%delete()
            call axes%delete()
            call result%delete()
            result=QJsonObject()
            call args%insert('detail','controls')
            call args%insert('offset',1)
            call args%insert('limit',1)
            call inspect_patch(studio,args,result,error)
            call read_single_patch_controls(rank,controls,id,studio%document%patches)
            axes=result%arrayValue('controls')
            point=axes%objectAt(0)
            position=point%arrayValue('position')
            call ut%test(ti)%check(name="An exact control page matches the native position and weight", group="studio_patch", &
                res=len(error)==0.and.axes%size()==1.and.point%intValue('point')==2.and. &
                all(abs(position%toDoubles()-controls%points(:,2))<1.0e-12_rk).and. &
                abs(point%doubleValue('weight')-controls%weights(2))<1.0e-12_rk,expected=.true.)
            ti = ti + 1
            call position%delete()
            call point%delete()
            call axes%delete()
            call result%delete()
            call args%delete()
            call commit_single_patch_knot(rank, rank, 3.0_rk, 1, .true., inserted, error, catalog=studio%document%patches)
            call ut%test(ti)%check(name="Removable inserted knot", group="studio_patch", &
                res=inserted, expected=1)
            ti = ti + 1
        end do
    end subroutine run_studio_patch_tests

end module forcad_test_studio_patch
