! author: Seyed Ali Ghasemi
! license: BSD 3-Clause

!> Report shared geometry and analysis failures through fordebug.
module forcad_core_diagnostics

    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite

    use fordebug, only: debug, debug_error

    use forcad_core_kinds, only: rk

    implicit none(type, external)
    private

    public :: check_fit_data, check_fit_settings, check_mapped_cells, check_quadrature, construction_error, empty_knot_interval, &
        fill_count_error, &
        fill_dimension_error, fit_control_failure, fit_cost_failure, fit_nonconvergence, &
        fit_rank_error, fit_rational_error, fit_size_error, fit_weight_failure, invalid_boundary, invalid_coordinate, &
        invalid_degree, invalid_element, invalid_embedding, invalid_frame, invalid_grid_embedding, invalid_knot_count, &
        invalid_knot_direction, invalid_query_grid, invalid_spline, invalid_trace, invalid_weight, knot_size_error, &
        mapping_dimension_error, mapping_extent_error, mapping_range_error, missing_controls, missing_filename, &
        missing_knots, missing_samples, negative_order, net_size_error, nonfinite_knot, nonfinite_query, &
        quadrature_failure, query_dimension_error, return_issue, sample_overflow, section_error, unclamped_boundary, &
        wrapped_boundary

contains

    pure subroutine invalid_spline(status, location)
        type(debug), intent(inout) :: status
        character(*), intent(in) :: location

        call status%set(code = 1028, category = "geometry", location = location, &
            message = "Complete spline geometry is required.", &
            suggestion = "Initialize matching control points, knots, degrees and weights.", severity = debug_error)
    end subroutine invalid_spline

    pure subroutine sample_overflow(status)
        type(debug), intent(inout) :: status

        call status%set(code = 1029, category = "geometry", location = "sample", &
            message = "A sampled point is outside the finite coordinate range.", &
            suggestion = "Rescale the controls or choose representable parameter values.", severity = debug_error)
    end subroutine sample_overflow

    !> Check custom lines, quads or hexes before replacing any cached samples.
    pure subroutine check_mapped_cells(status, cells, point_count, width)
        type(debug), intent(inout) :: status
        integer, intent(in), contiguous, optional :: cells(:, :)
        integer, intent(in) :: point_count, width

        if (.not. present(cells)) return
        if (size(cells, 2) /= width .or. any(cells < 1 .or. cells > point_count)) then
            call status%set(code = 1036, category = "geometry", location = "to_nurbs", &
                message = "Mapped cells have the wrong width or an invalid point index.", &
                suggestion = "Use one-based point indices and 2, 4 or 8 columns for lines, quads or hexes.", &
                severity = debug_error)
        end if
    end subroutine check_mapped_cells

    pure subroutine mapping_dimension_error(status)
        type(debug), intent(inout) :: status

        call status%set(code = 1030, category = "geometry", location = "to_nurbs", &
            message = "The input has too few points or coordinates.", &
            suggestion = "Supply at least one row and one coordinate per parameter direction.", severity = debug_error)
    end subroutine mapping_dimension_error

    pure subroutine mapping_extent_error(status)
        type(debug), intent(inout) :: status

        call status%set(code = 1031, category = "geometry", location = "to_nurbs", &
            message = "The input has zero extent in a parameter direction.", &
            suggestion = "Use points that span each parameter direction.", severity = debug_error)
    end subroutine mapping_extent_error

    pure subroutine mapping_range_error(status)
        type(debug), intent(inout) :: status

        call status%set(code = 1032, category = "geometry", location = "to_nurbs", &
            message = "The mapped coordinates are incomplete or nonfinite.", &
            suggestion = "Rescale the input coordinates and the control net.", severity = debug_error)
    end subroutine mapping_range_error

    pure subroutine invalid_grid_embedding(status, location)
        type(debug), intent(inout) :: status
        character(*), intent(in) :: location

        call status%set(code = 1033, category = "geometry", location = location, &
            message = "The grid requires two or three physical coordinates.", &
            suggestion = "Supply planar or spatial control points.", severity = debug_error)
    end subroutine invalid_grid_embedding

    pure subroutine missing_knots(status, location)
        type(debug), intent(inout) :: status
        character(*), intent(in) :: location

        call status%set(code = 1160, category = "parameterization", location = location, &
            message = "A knot vector is missing.", &
            suggestion = "Initialize a knot vector in every parameter direction.", severity = debug_error)
    end subroutine missing_knots

    pure subroutine invalid_element(status, location)
        type(debug), intent(inout) :: status
        character(*), intent(in) :: location

        call status%set(code = 1161, category = "parameterization", location = location, &
            message = "The requested active element does not exist.", &
            suggestion = "Choose a one-based index within the active element count.", severity = debug_error)
    end subroutine invalid_element

    pure subroutine invalid_trace(status, location)
        type(debug), intent(inout) :: status
        character(*), intent(in) :: location

        call status%set(code = 1168, category = "parameterization", location = location, &
            message = "The knot trace selector is invalid.", &
            suggestion = "Use -1, 0 or 1 for each parameter direction.", severity = debug_error)
    end subroutine invalid_trace

    pure subroutine invalid_query_grid(status, location)
        type(debug), intent(inout) :: status
        character(*), intent(in) :: location

        call status%set(code = 1169, category = "parameterization", location = location, &
            message = "A parameter direction has no usable samples.", &
            suggestion = "Supply finite parameters, a positive resolution or a previously created grid.", &
            severity = debug_error)
    end subroutine invalid_query_grid

    pure subroutine nonfinite_query(status, location)
        type(debug), intent(inout) :: status
        character(*), intent(in) :: location

        call status%set(code = 1170, category = "parameterization", location = location, &
            message = "A query parameter is not finite.", suggestion = "Use only finite parameter values.", &
            severity = debug_error)
    end subroutine nonfinite_query

    pure subroutine query_dimension_error(status, location)
        type(debug), intent(inout) :: status
        character(*), intent(in) :: location

        call status%set(code = 1171, category = "parameterization", location = location, &
            message = "The parameter coordinates do not match the spline rank.", &
            suggestion = "Supply one parameter per direction for each query point.", severity = debug_error)
    end subroutine query_dimension_error

    pure subroutine negative_order(status, location)
        type(debug), intent(inout) :: status
        character(*), intent(in) :: location

        call status%set(code = 1172, category = "parameterization", location = location, &
            message = "A derivative order is negative.", &
            suggestion = "Use nonnegative orders. Order zero returns the basis itself.", severity = debug_error)
    end subroutine negative_order

    pure subroutine missing_samples(status)
        type(debug), intent(inout) :: status

        call status%set(code = 1701, category = "exchange", location = "export_samples", &
            message = "The geometry has no sampled points.", &
            suggestion = "Call create before exporting sampled geometry.", severity = debug_error)
    end subroutine missing_samples

    pure subroutine missing_filename(status, location)
        type(debug), intent(inout) :: status
        character(*), intent(in) :: location

        call status%set(code = 1702, category = "exchange", location = location, &
            message = "The output filename is empty.", suggestion = "Provide a destination filename.", &
            severity = debug_error)
    end subroutine missing_filename

    pure subroutine fit_rational_error(status)
        type(debug), intent(inout) :: status

        call status%set(code = 1320, category = "analysis", location = "fit_bspline", &
            message = "Polynomial fitting cannot preserve nonuniform weights.", &
            suggestion = "Use fit_nurbs or reset the patch with uniform weights.", severity = debug_error)
    end subroutine fit_rational_error

    ! Validate only active rows and directions. A prepared basis may have no controls yet.
    pure subroutine check_fit_data(status, location, counts, controls, points, vector, grid)
        type(debug), intent(inout) :: status
        character(*), intent(in) :: location
        integer, intent(in) :: counts(:), controls(:)
        real(rk), intent(in) :: points(:, :)
        real(rk), optional, intent(in) :: vector(:), grid(:, :)
        integer :: i, rows
        logical :: ready

        if (any(counts < controls)) then
            call fit_count_error(status, location)
            return
        end if
        rows = 1
        do i = 1, size(counts)
            if (rows > huge(rows) / counts(i)) then
                call fit_overflow(status)
                return
            end if
            rows = rows * counts(i)
        end do
        if (size(points, 2) > huge(rows) / rows) then
            call fit_overflow(status)
            return
        end if
        ready = .false.
        if (present(vector)) ready = size(vector) >= rows
        if (present(grid)) ready = size(grid, 1) >= rows .and. size(grid, 2) >= size(counts)
        if (.not. ready .or. size(points, 1) < rows .or. size(points, 2) < 1) then
            call status%set(code = 1334, category = "analysis", location = location, &
                message = "The fitting data do not cover the requested grid.", &
                suggestion = "Supply a parameter per active direction and a position for each point.", severity = debug_error)
            return
        end if
        if (present(vector)) ready = all(ieee_is_finite(vector(:rows)))
        if (present(grid)) ready = all(ieee_is_finite(grid(:rows, :size(counts))))
        if (.not. ready .or. .not. all(ieee_is_finite(points(:rows, :)))) then
            call status%set(code = 1335, category = "analysis", location = location, &
                message = "An active parameter or position is not finite.", &
                suggestion = "Supply finite coordinates and parameters for all fitted samples.", severity = debug_error)
        end if

    contains

        pure subroutine fit_overflow(issue)
            type(debug), intent(inout) :: issue
            call issue%set(code = 1336, category = "analysis", location = location, &
                message = "The fitting grid exceeds the supported index range.", &
                suggestion = "Reduce the number of samples in each direction.", severity = debug_error)
        end subroutine fit_overflow
    end subroutine check_fit_data

    pure subroutine fit_count_error(status, location)
        type(debug), intent(inout) :: status
        character(*), intent(in) :: location

        call status%set(code = 1321, category = "analysis", location = location, &
            message = "A direction has fewer samples than control points.", &
            suggestion = "Add samples or reduce the control count in that direction.", severity = debug_error)
    end subroutine fit_count_error

    pure subroutine fit_rank_error(status)
        type(debug), intent(inout) :: status

        call status%set(code = 1322, category = "analysis", location = "fit_bspline", &
            message = "The least-squares design is numerically rank deficient.", &
            suggestion = "Spread the parameters over every active span or use fewer controls.", severity = debug_error)
    end subroutine fit_rank_error

    pure subroutine fit_size_error(status)
        type(debug), intent(inout) :: status

        call status%set(code = 1323, category = "analysis", location = "fit_nurbs", &
            message = "The rational fit requires at least two control points.", &
            suggestion = "Provide two or more control points and a nonempty sample grid.", severity = debug_error)
    end subroutine fit_size_error

    pure subroutine fit_control_failure(status)
        type(debug), intent(inout) :: status

        call status%set(code = 1324, category = "analysis", location = "fit_nurbs", &
            message = "The rational control-point solve failed.", &
            suggestion = "Check sample coverage and increase the control regularization.", severity = debug_error)
    end subroutine fit_control_failure

    pure subroutine fit_cost_failure(status)
        type(debug), intent(inout) :: status

        call status%set(code = 1325, category = "analysis", location = "fit_nurbs", &
            message = "The nonlinear fitting residual is not finite.", &
            suggestion = "Rescale the samples and check the initial controls and weights.", severity = debug_error)
    end subroutine fit_cost_failure

    pure subroutine fit_weight_failure(status)
        type(debug), intent(inout) :: status

        call status%set(code = 1326, category = "analysis", location = "fit_nurbs", &
            message = "The rational weight solve failed.", &
            suggestion = "Increase the damping or log-weight regularization.", severity = debug_error)
    end subroutine fit_weight_failure

    pure subroutine fit_nonconvergence(status)
        type(debug), intent(inout) :: status

        call status%set(code = 109, category = "analysis", location = "fit_nurbs", &
            message = "Nonlinear NURBS fitting did not converge.", &
            suggestion = "Increase the iteration limit or relax the tolerance.", severity = debug_error)
    end subroutine fit_nonconvergence

    pure subroutine check_fit_settings(maxit, tolerance, regularization, damping, weight_penalty, err)
        integer, intent(in) :: maxit
        real(rk), intent(in) :: tolerance, regularization, damping, weight_penalty
        type(debug), intent(inout) :: err
        real(rk) :: penalties(3)

        penalties = [regularization, damping, weight_penalty]
        if (maxit < 1) then
            call err%set(code = 1327, category = "analysis", location = "fit_nurbs", &
                message = "The iteration limit is not positive.", suggestion = "Set max_iterations to at least one.", &
                severity = debug_error)
        else if (.not. ieee_is_finite(tolerance) .or. tolerance < 0) then
            call err%set(code = 1328, category = "analysis", location = "fit_nurbs", &
                message = "The fitting tolerance is negative or nonfinite.", &
                suggestion = "Set a finite, nonnegative tolerance.", severity = debug_error)
        else if (.not. all(ieee_is_finite(penalties)) .or. any(penalties < 0)) then
            call err%set(code = 1329, category = "analysis", location = "fit_nurbs", &
                message = "A damping or regularization coefficient is negative or nonfinite.", &
                suggestion = "Use finite, nonnegative values for mu0, lambda_xc and reg_logw.", severity = debug_error)
        end if
    end subroutine check_fit_settings

    pure subroutine invalid_frame(status, location)
        type(debug), intent(inout) :: status
        character(*), intent(in) :: location

        call status%set(code = 1026, category = "geometry", location = location, &
            message = "The coordinate frame is invalid.", &
            suggestion = "Use a finite origin and three orthonormal, right-handed axes.", severity = debug_error)
    end subroutine invalid_frame

    pure subroutine invalid_embedding(status, location)
        type(debug), intent(inout) :: status
        character(*), intent(in) :: location

        call status%set(code = 1027, category = "geometry", location = location, &
            message = "The geometry needs three physical coordinates.", &
            suggestion = "Supply one X, Y and Z coordinate per control point.", severity = debug_error)
    end subroutine invalid_embedding

    pure subroutine construction_error(err, location, code, message, suggestion, detail)
        type(debug), intent(out) :: err
        character(*), intent(in) :: location, message, suggestion
        integer, intent(in) :: code
        character(:), allocatable, optional, intent(out) :: detail

        call err%set(code = code, category = "construction", location = location, message = message, &
            suggestion = suggestion, severity = debug_error)
        if (present(detail)) detail = message
    end subroutine construction_error

    pure subroutine section_error(err, cause, i, detail, sources)
        type(debug), intent(out) :: err
        type(debug), intent(in) :: cause
        character(:), allocatable, optional, intent(out) :: detail
        integer, intent(in) :: i
        integer, optional, intent(in) :: sources(:)
        integer :: source
        character(32) :: buffer

        err = cause
        if (present(detail)) then
            source = i
            if (present(sources)) source = sources(i)
            write(buffer, "(i0)") source
            detail = "Section " // trim(buffer) // ". " // trim(cause%get_message())
        end if
    end subroutine section_error

    pure subroutine net_size_error(err, location, detail)
        type(debug), intent(out) :: err
        character(*), intent(in) :: location
        character(:), allocatable, optional, intent(out) :: detail
        call construction_error(err, location, 1203, "The requested control net exceeds the index range.", &
            "Reduce the control count or construct the shape in smaller sections.", detail)
    end subroutine net_size_error

    pure subroutine wrapped_boundary(err, detail)
        type(debug), intent(out) :: err
        character(:), allocatable, optional, intent(out) :: detail
        call construction_error(err, "fill", 1256, "A boundary parameter is wrapped.", &
            "Use open boundaries in every direction.", detail)
    end subroutine wrapped_boundary

    pure subroutine fill_dimension_error(err, location, detail)
        type(debug), intent(out) :: err
        character(*), intent(in) :: location
        character(:), allocatable, optional, intent(out) :: detail
        call construction_error(err, location, 1257, "Boundary coordinate dimensions disagree or are too small.", &
            "Use one dimension throughout, at least two coordinates for curves or three for faces.", detail)
    end subroutine fill_dimension_error

    pure subroutine unclamped_boundary(err, location, detail)
        type(debug), intent(out) :: err
        character(*), intent(in) :: location
        character(:), allocatable, optional, intent(out) :: detail
        call construction_error(err, location, 1258, "A boundary parameter is not open and clamped.", &
            "Use positive degrees and clamp both ends of each open parameter interval.", detail)
    end subroutine unclamped_boundary

    pure subroutine fill_count_error(err, location, detail)
        type(debug), intent(out) :: err
        character(*), intent(in) :: location
        character(:), allocatable, optional, intent(out) :: detail
        call construction_error(err, location, 1254, "The number of boundaries does not match the fill.", &
            "Use four curves for a surface or six surfaces for a volume.", detail)
    end subroutine fill_count_error

    pure subroutine invalid_boundary(err, cause, i, location, detail)
        type(debug), intent(out) :: err
        type(debug), intent(in) :: cause
        integer, intent(in) :: i
        character(*), intent(in) :: location
        character(:), allocatable, optional, intent(out) :: detail
        character(32) :: label
        if (.not. cause%ok) then
            call section_error(err, cause, i, detail)
            return
        end if
        write(label, "(i0)") i
        call construction_error(err, location, 1255, "Boundary " // trim(label) // " has no valid control net.", &
            "Construct a valid open boundary before filling.", detail)
    end subroutine invalid_boundary

    pure subroutine missing_controls(err, location)
        type(debug), intent(inout) :: err
        character(*), intent(in) :: location

        call err%set(code = 1006, category = "geometry", location = location, &
            message = "The control net has no coordinates.", &
            suggestion = "Provide at least one control point with at least one coordinate.", severity = debug_error)
    end subroutine missing_controls

    pure subroutine invalid_coordinate(err, location)
        type(debug), intent(inout) :: err
        character(*), intent(in) :: location

        call err%set(code = 1007, category = "geometry", location = location, &
            message = "A control coordinate is not finite.", &
            suggestion = "Replace NaN or infinite coordinates with finite values.", severity = debug_error)
    end subroutine invalid_coordinate

    pure subroutine invalid_weight(err, location)
        type(debug), intent(inout) :: err
        character(*), intent(in) :: location

        call err%set(code = 1003, category = "geometry", location = location, &
            message = "A control weight is nonpositive or nonfinite.", &
            suggestion = "Use a finite weight greater than zero for every control point.", severity = debug_error)
    end subroutine invalid_weight

    ! Internal quadrature implementation shared by single-patch curves, surfaces and volumes.

    ! Keep diagnostics out of quadrature loops. Only the final failure needs a message.
    pure subroutine quadrature_failure(status, location, collapsed, err)
        type(debug), intent(inout) :: status
        character(*), intent(in) :: location
        logical, intent(in) :: collapsed
        type(debug), optional, intent(out) :: err
        type(debug) :: issue

        if (collapsed) then
            call issue%set(code = 1330, category = "analysis", location = location, &
                message = "A Gauss point cannot be distinguished from its span boundary.", &
                suggestion = "Rescale the knot interval or reduce the quadrature count.", severity = debug_error)
        else
            call issue%set(code = 108, category = "analysis", location = location, &
                message = "A quadrature contribution is singular, inverted or outside the numerical range.", &
                suggestion = "Check the Jacobian, orientation and coordinate scale.", severity = debug_error)
        end if
        call return_issue(status, issue, err)
    end subroutine quadrature_failure

    pure subroutine return_issue(status, issue, err)
        type(debug), intent(inout) :: status
        type(debug), intent(in) :: issue
        type(debug), optional, intent(out) :: err

        if (present(err)) then
            err = issue
        else
            status = issue
        end if
    end subroutine return_issue

    ! Ensure the tensor quadrature count can be used as an array extent.
    pure subroutine check_quadrature(counts, location, total, issue)
        integer, intent(in) :: counts(:)
        character(*), intent(in) :: location
        integer, intent(out) :: total
        type(debug), intent(inout) :: issue
        integer :: i

        total = 1
        do i = 1, size(counts)
            if (counts(i) < 1) then
                call issue%set(code = 1331, category = "analysis", location = location, &
                    message = "A quadrature count is zero or negative.", &
                    suggestion = "Use a positive quadrature count in each parameter direction.", severity = debug_error)
                return
            end if
            if (total > huge(total) / counts(i)) then
                call issue%set(code = 1332, category = "analysis", location = location, &
                    message = "The quadrature grid exceeds the supported index range.", &
                    suggestion = "Reduce the number of Gauss points in each parameter direction.", &
                    severity = debug_error)
                return
            end if
            total = total * counts(i)
        end do
    end subroutine check_quadrature

    pure subroutine knot_size_error(err)
        type(debug), intent(inout) :: err
        call err%set(code = 1142, category = "parameterization", location = "define", &
            message = "The knot vector exceeds the supported index range.", &
            suggestion = "Use fewer control points, a lower degree or smaller multiplicities.", severity = debug_error)
    end subroutine knot_size_error

    pure subroutine invalid_degree(err)
        type(debug), intent(inout) :: err
        call err%set(code = 1101, category = "parameterization", location = "define", &
            message = "The degree is incompatible with the control count.", &
            suggestion = "Use a nonnegative degree smaller than the number of controls.", severity = debug_error)
    end subroutine invalid_degree

    pure subroutine invalid_knot_count(err)
        type(debug), intent(inout) :: err
        call err%set(code = 1102, category = "parameterization", location = "define", &
            message = "The knot count does not match the degree and control count.", &
            suggestion = "Supply one more knot than the sum of the control count and degree.", severity = debug_error)
    end subroutine invalid_knot_count

    pure subroutine empty_knot_interval(err)
        type(debug), intent(inout) :: err
        call err%set(code = 1106, category = "parameterization", location = "define", &
            message = "The active parameter interval has zero length.", suggestion = "Use distinct active endpoints.", &
            severity = debug_error)
    end subroutine empty_knot_interval

    pure subroutine nonfinite_knot(err, operation)
        type(debug), intent(inout) :: err
        character(*), intent(in) :: operation

        call err%set(code = 1103, severity = debug_error, category = "parameterization", location = operation, &
            message = "A knot value is not finite.", suggestion = "Supply finite knot values.")
    end subroutine nonfinite_knot

    pure subroutine invalid_knot_direction(err, operation)
        type(debug), intent(inout) :: err

        character(*), optional, intent(in) :: operation
        character(32) :: location

        location = "set_knots"
        if (present(operation)) location = operation
        call err%set(code = 1121, severity = debug_error, category = "parameterization", location = trim(location), &
            message = "The patch has no such parameter direction.", &
            suggestion = "Choose a direction present on the patch.")
    end subroutine invalid_knot_direction
end module forcad_core_diagnostics
