module test_studio_measurements
    use forunittest, only: unit_tests
    use forcad_core, only: rk
    use forcad_studio_core_primitives, only: line_shape, rectangle_shape, box_shape
    use forcad_studio_construction, only: construct_studio_primitive
    use forcad_studio_document, only: studio_document_t
    use forcad_studio_edit_history, only: document_undo_stamp
    use forcad_studio_measurements, only: measurement_unit, measurement_t, measure_document_geometry, measure_document_selection
    use forcad_studio_selection, only: selection_target_t, selection_patch, pick_face, pick_edge
    use forcad_studio_units, only: unit_cm, unit_mm
    use, intrinsic :: iso_fortran_env, only: int64
    implicit none(type, external)
    private
    integer, parameter, public :: measurements_checks = 21
    public :: run_measurements_tests

contains

    subroutine run_measurements_tests(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti

        type(studio_document_t) :: doc
        type(measurement_t) :: parts(3)
        integer, parameter :: primitive(3) = [line_shape, rectangle_shape, box_shape]
        real(rk), parameter :: expected(3) = [20.0_rk, 600.0_rk, 24000.0_rk]
        real(rk) :: values(3), result
        integer(int64) :: before
        integer :: i, rank, id
        character(:), allocatable :: error
        logical :: changed, reversed

        doc%model_unit = unit_cm
        doc%display_unit = unit_mm
        do i = 1, 3
            values = [2.0_rk, 3.0_rk, 4.0_rk]
            if (i == 1) values(2:) = 0.0_rk
            call construct_studio_primitive(primitive(i), 'Fixture', [0.0_rk, 0.0_rk, 0.0_rk], values, rank, id, &
                error, doc%patches)
            call ut%test(ti)%check(name="Created primitive rank", group="studio_measurements", &
                res=rank, expected=i)
            ti = ti + 1
            before = document_undo_stamp(doc)
            call measure_document_geometry(doc, rank, [id, id], result, error)
            call ut%test(ti)%check(name="Measurement accepts an unweighted primitive", group="studio_measurements", &
                res=len(error), expected=0)
            ti = ti + 1
            call ut%test(ti)%check(name="Duplicate picks count once in display units", group="studio_measurements", &
                res=result, expected=expected(i), tol=1.0e-8_rk)
            ti = ti + 1
            call ut%test(ti)%check(name="Measuring preserves undo history", group="studio_measurements", &
                res=document_undo_stamp(doc) == before, expected=.true.)
            ti = ti + 1
        end do
        call ut%test(ti)%check(name="Surface measurement units", group="studio_measurements", &
            res=measurement_unit(doc, 2) == 'mm²', expected=.true.)
        ti = ti + 1
        call ut%test(ti)%check(name="Volume measurement units", group="studio_measurements", &
            res=measurement_unit(doc, 3) == 'mm³', expected=.true.)
        ti = ti + 1
        call measure_document_geometry(doc, 3, [0], result, error)
        call ut%test(ti)%check(name="Missing geometry has a diagnostic", group="studio_measurements", &
            res=len(error) > 0, expected=.true.)
        ti = ti + 1
        call doc%patches%reverse(3, 1, changed, error, patch_id=id)
        call measure_document_geometry(doc, 3, [id], result, error, reversed)
        call measure_document_selection(doc,[selection_target_t(selection_patch,id,3)],parts)
        call ut%test(ti)%check(name="Studio keeps the Core orientation warning and numeric result",group="studio_measurements", &
            res=parts(3)%diagnostic%has_warning().and.parts(3)%diagnostic%get_code()==1301.and. &
                parts(3)%diagnostic%get_location()=='volume'.and.parts(3)%value==result,expected=.true.)
        ti=ti+1
        call ut%test(ti)%check(name="Reversed volume reports its orientation", group="studio_measurements", &
            res=reversed, expected=.true.)
        ti = ti + 1
        call ut%test(ti)%check(name="Reversed volume has positive magnitude", group="studio_measurements", &
            res=result, expected=expected(3), tol=1.0e-8_rk)
        ti = ti + 1
        call measure_document_selection(doc, [selection_target_t(selection_patch, id, 3, item=1, feature=pick_face), &
            selection_target_t(selection_patch, id, 3, item=1, feature=pick_edge)], parts)
        call ut%test(ti)%check(name="Selected face and edge have separate dimensions", group="studio_measurements", &
            res=parts%count, expected=[1, 1, 0])
        ti = ti + 1
        call ut%test(ti)%check(name="Exact volume edge length", group="studio_measurements", &
            res=parts(1)%value, expected=20.0_rk, tol=1.0e-8_rk)
        ti = ti + 1
        call ut%test(ti)%check(name="Exact volume face area", group="studio_measurements", &
            res=parts(2)%value, expected=1200.0_rk, tol=1.0e-8_rk)
        ti = ti + 1
    end subroutine run_measurements_tests

end module test_studio_measurements
