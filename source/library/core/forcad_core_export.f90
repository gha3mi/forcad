! author: Seyed Ali Ghasemi
! license: BSD 3-Clause

!> Write IGES sections and legacy VTK data in ASCII or binary form.
module forcad_core_export

    use, intrinsic :: ieee_arithmetic, only: ieee_support_datatype
    use, intrinsic :: iso_fortran_env, only: file_storage_size, int8, int32, int64, real64

    use fordebug, only: debug, debug_error

    use forcad_core_diagnostics, only: invalid_grid_embedding, missing_filename
    use forcad_core_grid, only: quad_perimeter
    use forcad_core_kinds, only: rk

    implicit none(type, external)
    private

    public :: write_vtk, save_iges_sections

contains

    ! forIGES builds the sections. Write the records here so I/O errors reach the caller.
    subroutine save_iges_sections(filename, start, global, directory, parameters, err)
        use foriges, only: maketsection
        character(*), intent(in) :: filename
        character(80), intent(in) :: start(:), global(:), directory(:), parameters(:)
        type(debug), intent(inout) :: err
        character(80) :: trailer
        integer :: unit, io, closed

        call maketsection(size(start), size(global), size(directory), size(parameters), trailer)
        open(newunit = unit, file = filename, action = "write", status = "replace", iostat = io)
        if (io /= 0) then
            call output_open_error(err, "export_iges")
            return
        end if
        write(unit, "(a)", iostat = io) start, global, directory, parameters, trailer
        close(unit, iostat = closed)
        if (io /= 0 .or. closed /= 0) call output_write_error(err, "export_iges")
    end subroutine save_iges_sections

    pure subroutine output_open_error(status, location)
        type(debug), intent(inout) :: status
        character(*), intent(in) :: location

        call status%set(code = 1703, category = "exchange", location = location, &
            message = "The destination could not be opened for writing.", &
            suggestion = "Choose a writable folder and check the filename.", severity = debug_error)
    end subroutine output_open_error

    pure subroutine output_write_error(status, location)
        type(debug), intent(inout) :: status
        character(*), intent(in) :: location

        call status%set(code = 1704, category = "exchange", location = location, &
            message = "The output file could not be written completely.", &
            suggestion = "Check free space and write permissions before exporting again.", severity = debug_error)
    end subroutine output_write_error

    !> Write points, connectivity, and optional scalar fields in legacy VTK format.
    !!
    !! Connectivity is one-based on input and converted to VTK's zero-based
    !! indices; every index must lie in `1:size(points,1)`, but this is not
    !! checked. Two-dimensional points are emitted with a zero z coordinate.
    !! `vtkCellType=4` selects `POLYDATA/LINES` and permits any common row width.
    !! Other cell types require 2, 4, or 8 nodes per row and use ForCAD's
    !! line/quad/hex tensor-node reordering. The caller must pair the row width
    !! with the semantically correct VTK cell identifier.
    !!
    !! Point fields are emitted only when both `point_data` and `field_names`
    !! are present. Cell fields follow the same rule for `cell_data` and
    !! `cell_field_names`. Corresponding names are written verbatim after
    !! trimming and must already be valid VTK scalar identifiers. Supplying
    !! only one member of either data-name pair omits that association.
    !!
    !! Binary output converts coordinates and fields to IEEE `real64` and
    !! explicitly serializes big-endian 64-bit reals and 32-bit integers as
    !! required by the legacy format. Headers and binary blocks share one
    !! unformatted stream; explicit ASCII line feeds make the byte layout
    !! independent of the operating system's formatted-record convention. It
    !! requires 8-bit file storage units and the corresponding intrinsic
    !! integer and IEEE real kinds. Recognized encodings are exactly the lower-,
    !! title-, and upper-case forms of `ascii` and `binary`; binary is the
    !! default.
    !!
    !! Pass err to receive metadata and I/O failures. Invalid metadata
    !! leaves the destination untouched.
    !!
    !! Format reference: [VTK Legacy File Format](https://docs.vtk.org/en/latest/vtk_file_formats/vtk_legacy_file_format.html).
    impure subroutine write_vtk(filename, points, elemconn, vtkcelltype, point_data, field_names, encoding, &
        cell_data, cell_field_names, err)
        character(len = *), intent(in) :: filename
            !! Destination path.
        real(rk), intent(in), contiguous :: points(:, :)
            !! Coordinates, shape `[npoint,2]` or `[npoint,3]`.
        integer, intent(in), contiguous :: elemconn(:, :) ! for VTK_POLY_LINE all rows have same nn
            !! One-based cell connectivity, one cell per row.
        integer, intent(in) :: vtkcelltype
            !! Numeric VTK legacy cell identifier.
        real(rk), intent(in), contiguous, optional :: point_data(:, :) ! [npoints, nfields]
            !! Optional scalar fields, shape `[npoint,nfield]`.
        character(len = *), intent(in), contiguous, optional :: field_names(:)
            !! Optional names corresponding to `point_data` columns.
        character(len = *), intent(in), optional :: encoding
            !! Optional `"ASCII"` or `"BINARY"`; binary is the default.
        real(rk), intent(in), contiguous, optional :: cell_data(:, :)
            !! Optional scalar cell fields, shape `[ncell,nfield]`.
        character(len = *), intent(in), contiguous, optional :: cell_field_names(:)
            !! Optional names corresponding to `cell_data` columns.

        type(debug), optional, intent(out) :: err
        integer :: byte_count, i, j, ne, np, nn, n, nunit, io, closed
        integer(int8) :: byte_buffer(8192)
        character(len = 128) :: header
        character(len = 6) :: encoding_
        character, parameter :: lf = achar(10)
        integer, parameter :: vtk_node_order(8) = [quad_perimeter, 4 + quad_perimeter]
        logical :: is_polyline

        ne = size(elemconn, 1)
        nn = size(elemconn, 2)
        np = size(points, 1)
        if (len_trim(filename) == 0) then
            if (present(err)) call missing_filename(err, "export_vtk")
            return
        end if
        if (int(ne, int64) * (int(nn, int64) + 1) > huge(n)) then
            if (present(err)) call err%set(code = 1705, category = "exchange", location = "export_vtk", &
                message = "The VTK connectivity exceeds the index range.", &
                suggestion = "Split the mesh into smaller pieces before exporting.", severity = debug_error)
            return
        end if
        n = ne * (nn + 1)

        is_polyline = (vtkcelltype == 4) ! VTK_POLY_LINE

        if (present(encoding)) then
            select case (trim(encoding))
            case ("ascii", "ASCII", "Ascii")
                encoding_ = "ASCII"
            case ("binary", "BINARY", "Binary")
                encoding_ = "BINARY"
            case default
                if (present(err)) call err%set(code = 1706, category = "exchange", location = "export_vtk", &
                    message = "The VTK encoding is unknown.", suggestion = "Choose ASCII or BINARY.", &
                    severity = debug_error)
                return
            end select
        else
            encoding_ = "BINARY"
        end if

        if (size(points, 2) /= 2 .and. size(points, 2) /= 3) then
            if (present(err)) call invalid_grid_embedding(err, "export_vtk")
            return
        end if
        if ((is_polyline .and. nn < 2) .or. (.not. is_polyline .and. nn /= 2 .and. nn /= 4 .and. nn /= 8)) then
            if (present(err)) call err%set(code = 1707, category = "exchange", location = "export_vtk", &
                message = "The VTK cell width is unsupported.", &
                suggestion = "Use two, four or eight nodes, or at least two nodes for a polyline.", &
                severity = debug_error)
            return
        end if
        if (any(elemconn < 1 .or. elemconn > np)) then
            if (present(err)) call err%set(code = 1708, category = "exchange", location = "export_vtk", &
                message = "A VTK cell references a missing point.", &
                suggestion = "Use one-based node indices within the supplied points.", severity = debug_error)
            return
        end if
        if (.not. valid_fields(point_data, field_names, np)) then
            if (present(err)) call err%set(code = 1709, category = "exchange", location = "export_vtk", &
                message = "The VTK point fields do not match the grid.", &
                suggestion = "Provide one row per point and a name for each field.", severity = debug_error)
            return
        end if
        if (.not. valid_fields(cell_data, cell_field_names, ne)) then
            if (present(err)) call err%set(code = 1710, category = "exchange", location = "export_vtk", &
                message = "The VTK cell fields do not match the grid.", &
                suggestion = "Provide one row per cell and a name for each field.", severity = debug_error)
            return
        end if
        if (encoding_ == "ASCII") then
            open(newunit = nunit, file = filename, action = "write", status = "replace", iostat = io)
        else
            if (file_storage_size /= 8 .or. bit_size(0_int8) /= 8 .or. bit_size(0_int32) /= 32 .or. &
                bit_size(0_int64) /= 64 .or. storage_size(0.0_real64) /= 64 .or. &
                .not. ieee_support_datatype(0.0_real64)) then
                if (present(err)) call err%set(code = 1711, category = "exchange", location = "export_vtk", &
                    message = "The platform does not support binary VTK output.", &
                    suggestion = "Select ASCII encoding.", severity = debug_error)
                return
            end if
            open(newunit = nunit, file = filename, access = "stream", form = "unformatted", action = "write", &
                status = "replace", iostat = io)
        end if
        if (io /= 0) then
            if (present(err)) call output_open_error(err, "export_vtk")
            return
        end if

        if (encoding_ == "ASCII") then
            if (io == 0) write(nunit, "(a)", iostat = io) "# vtk DataFile Version 2.0"
            if (io == 0) write(nunit, "(a)", iostat = io) "Generated by ForCAD"
            if (io == 0) write(nunit, "(a)", iostat = io) "ASCII"
            if (is_polyline) then
                if (io == 0) write(nunit, "(a)", iostat = io) "DATASET POLYDATA"
            else
                if (io == 0) write(nunit, "(a)", iostat = io) "DATASET UNSTRUCTURED_GRID"
            end if

            if (io == 0) write(nunit, "(a,1x,g0,1x,a)", iostat = io) "POINTS", np, "double"
            if (size(points, 2) == 2) then
                if (io == 0) write(nunit, "(g0,1x,g0,1x,g0)", iostat = io)(points(i, 1), points(i, 2), 0.0_rk, i = 1, &
                    np)
            else
                if (io == 0) write(nunit, "(g0,1x,g0,1x,g0)", iostat = io)(points(i, 1), points(i, 2), points(i, 3), &
                    i = 1, np)
            end if

            if (is_polyline) then
                if (io == 0) write(nunit, "(a,1x,g0,1x,g0)", iostat = io) "LINES", ne, n
                do i = 1, ne
                    if (io == 0) write(nunit, "(g0, *(1x,g0))", iostat = io) nn, (elemconn(i, j) - 1, j = 1, nn)
                end do
            else
                if (io == 0) write(nunit, "(a,1x,g0,1x,g0)", iostat = io) "CELLS", ne, n
                select case (nn)
                case (2)
                    if (io == 0) write(nunit, "(g0,1x,g0,1x,g0)", iostat = io)(2, elemconn(i, 1) - 1, elemconn(i, &
                        2) - 1, i = 1, ne)
                case (4)
                    if (io == 0) write(nunit, "(g0,1x,g0,1x,g0,1x,g0)", iostat = io)(4, elemconn(i, 1) - 1, &
                        elemconn(i, 2) - 1, elemconn(i, 4) - 1, elemconn(i, 3) - 1, i = 1, ne)
                case default ! Eight-node hexahedra
                    if (io == 0) write(nunit, "(g0,1x,g0,1x,g0,1x,g0,1x,g0,1x,g0,1x,g0,1x,g0,1x,g0)", iostat = io)(8, &
                        elemconn(i, 1) - 1, elemconn(i, 2) - 1, elemconn(i, 4) - 1, elemconn(i, 3) - 1, elemconn(i, &
                        5) - 1, elemconn(i, 6) - 1, elemconn(i, 8) - 1, elemconn(i, 7) - 1, i = 1, ne)
                end select

                if (io == 0) write(nunit, "(a,1x,g0)", iostat = io) "CELL_TYPES", ne
                if (io == 0) write(nunit, "(g0)", iostat = io)(vtkcelltype, i = 1, ne)
            end if

            if (present(point_data) .and. present(field_names)) then
                if (io == 0) write(nunit, "(a,1x,g0)", iostat = io) "POINT_DATA", size(point_data, 1)
                do i = 1, size(point_data, 2)
                    if (io == 0) write(nunit, "(a,1x,a,1x,a)", iostat = io) "SCALARS", trim(field_names(i)), "double"
                    if (io == 0) write(nunit, "(a)", iostat = io) "LOOKUP_TABLE default"
                    if (io == 0) write(nunit, "(g0)", iostat = io)(point_data(j, i), j = 1, size(point_data, 1))
                end do
            end if
            if (present(cell_data) .and. present(cell_field_names)) then
                if (io == 0) write(nunit, "(a,1x,g0)", iostat = io) "CELL_DATA", size(cell_data, 1)
                do i = 1, size(cell_data, 2)
                    if (io == 0) write(nunit, "(a,1x,a,1x,a)", iostat = io) "SCALARS", trim(cell_field_names(i)), &
                        "double"
                    if (io == 0) write(nunit, "(a)", iostat = io) "LOOKUP_TABLE default"
                    if (io == 0) write(nunit, "(g0)", iostat = io)(cell_data(j, i), j = 1, size(cell_data, 1))
                end do
            end if

        else
            if (io == 0) write(nunit, iostat = io) "# vtk DataFile Version 2.0", lf
            if (io == 0) write(nunit, iostat = io) "Generated by ForCAD", lf
            if (io == 0) write(nunit, iostat = io) "BINARY", lf
            if (is_polyline) then
                if (io == 0) write(nunit, iostat = io) "DATASET POLYDATA", lf
            else
                if (io == 0) write(nunit, iostat = io) "DATASET UNSTRUCTURED_GRID", lf
            end if

            write(header, "(a,1x,g0,1x,a)") "POINTS", np, "double"
            if (io == 0) write(nunit, iostat = io) header(:len_trim(header)), lf
            byte_count = 0
            do i = 1, np
                do j = 1, size(points, 2)
                    if (byte_count == size(byte_buffer)) then
                        if (io == 0) write(nunit, iostat = io) byte_buffer
                        byte_count = 0
                    end if
                    call pack_big_endian_real64(value = real(points(i, j), real64), bytes = byte_buffer, &
                        offset = byte_count)
                    byte_count = byte_count + 8
                end do
                if (size(points, 2) == 2) then
                    if (byte_count == size(byte_buffer)) then
                        if (io == 0) write(nunit, iostat = io) byte_buffer
                        byte_count = 0
                    end if
                    call pack_big_endian_real64(value = 0.0_real64, bytes = byte_buffer, offset = byte_count)
                    byte_count = byte_count + 8
                end if
            end do
            if (byte_count > 0 .and. io == 0) write(nunit, iostat = io) byte_buffer(:byte_count)
            if (io == 0) write(nunit, iostat = io) lf

            if (is_polyline) then
                write(header, "(a,1x,g0,1x,g0)") "LINES", ne, n
                if (io == 0) write(nunit, iostat = io) header(:len_trim(header)), lf
                byte_count = 0
                do i = 1, ne
                    if (byte_count == size(byte_buffer)) then
                        if (io == 0) write(nunit, iostat = io) byte_buffer
                        byte_count = 0
                    end if
                    call pack_big_endian_int32(value = int(nn, int32), bytes = byte_buffer, offset = byte_count)
                    byte_count = byte_count + 4
                    do j = 1, nn
                        if (byte_count == size(byte_buffer)) then
                            if (io == 0) write(nunit, iostat = io) byte_buffer
                            byte_count = 0
                        end if
                        call pack_big_endian_int32(value = int(elemconn(i, j) - 1, int32), bytes = byte_buffer, &
                            offset = byte_count)
                        byte_count = byte_count + 4
                    end do
                end do
                if (byte_count > 0 .and. io == 0) write(nunit, iostat = io) byte_buffer(:byte_count)
                if (io == 0) write(nunit, iostat = io) lf
            else
                write(header, "(a,1x,g0,1x,g0)") "CELLS", ne, n
                if (io == 0) write(nunit, iostat = io) header(:len_trim(header)), lf
                byte_count = 0
                do i = 1, ne
                    if (byte_count == size(byte_buffer)) then
                        if (io == 0) write(nunit, iostat = io) byte_buffer
                        byte_count = 0
                    end if
                    call pack_big_endian_int32(value = int(nn, int32), bytes = byte_buffer, offset = byte_count)
                    byte_count = byte_count + 4
                    do j = 1, nn
                        if (byte_count == size(byte_buffer)) then
                            if (io == 0) write(nunit, iostat = io) byte_buffer
                            byte_count = 0
                        end if
                        call pack_big_endian_int32(value = int(elemconn(i, vtk_node_order(j)) - 1, int32), &
                            bytes = byte_buffer, offset = byte_count)
                        byte_count = byte_count + 4
                    end do
                end do
                if (byte_count > 0 .and. io == 0) write(nunit, iostat = io) byte_buffer(:byte_count)
                if (io == 0) write(nunit, iostat = io) lf

                write(header, "(a,1x,g0)") "CELL_TYPES", ne
                if (io == 0) write(nunit, iostat = io) header(:len_trim(header)), lf
                byte_count = 0
                do i = 1, ne
                    if (byte_count == size(byte_buffer)) then
                        if (io == 0) write(nunit, iostat = io) byte_buffer
                        byte_count = 0
                    end if
                    call pack_big_endian_int32(value = int(vtkcelltype, int32), bytes = byte_buffer, &
                        offset = byte_count)
                    byte_count = byte_count + 4
                end do
                if (byte_count > 0 .and. io == 0) write(nunit, iostat = io) byte_buffer(:byte_count)
                if (io == 0) write(nunit, iostat = io) lf
            end if

            if (present(point_data) .and. present(field_names)) then
                write(header, "(a,1x,g0)") "POINT_DATA", size(point_data, 1)
                if (io == 0) write(nunit, iostat = io) header(:len_trim(header)), lf

                do i = 1, size(point_data, 2)
                    if (io == 0) write(nunit, iostat = io) "SCALARS ", trim(field_names(i)), " double", lf
                    if (io == 0) write(nunit, iostat = io) "LOOKUP_TABLE default", lf
                    byte_count = 0
                    do j = 1, size(point_data, 1)
                        if (byte_count == size(byte_buffer)) then
                            if (io == 0) write(nunit, iostat = io) byte_buffer
                            byte_count = 0
                        end if
                        call pack_big_endian_real64(value = real(point_data(j, i), real64), bytes = byte_buffer, &
                            offset = byte_count)
                        byte_count = byte_count + 8
                    end do
                    if (byte_count > 0 .and. io == 0) write(nunit, iostat = io) byte_buffer(:byte_count)
                    if (io == 0) write(nunit, iostat = io) lf
                end do
            end if
            if (present(cell_data) .and. present(cell_field_names)) then
                write(header, "(a,1x,g0)") "CELL_DATA", size(cell_data, 1)
                if (io == 0) write(nunit, iostat = io) header(:len_trim(header)), lf

                do i = 1, size(cell_data, 2)
                    if (io == 0) write(nunit, iostat = io) "SCALARS ", trim(cell_field_names(i)), " double", lf
                    if (io == 0) write(nunit, iostat = io) "LOOKUP_TABLE default", lf
                    byte_count = 0
                    do j = 1, size(cell_data, 1)
                        if (byte_count == size(byte_buffer)) then
                            if (io == 0) write(nunit, iostat = io) byte_buffer
                            byte_count = 0
                        end if
                        call pack_big_endian_real64(value = real(cell_data(j, i), real64), bytes = byte_buffer, &
                            offset = byte_count)
                        byte_count = byte_count + 8
                    end do
                    if (byte_count > 0 .and. io == 0) write(nunit, iostat = io) byte_buffer(:byte_count)
                    if (io == 0) write(nunit, iostat = io) lf
                end do
            end if
        end if
        close(nunit, iostat = closed)
        if (io /= 0 .or. closed /= 0) then
            if (present(err)) call output_write_error(err, "export_vtk")
        end if

    contains

        pure logical function valid_fields(values, names, count_) result(ok)
            real(rk), optional, intent(in) :: values(:, :)
            character(*), optional, intent(in) :: names(:)
            integer, intent(in) :: count_

            ok = present(values) .eqv. present(names)
            if (present(values) .and. present(names)) ok = size(values, 1) == count_ .and. size(names) >= size(values, &
                2)
        end function valid_fields
    end subroutine write_vtk

    !> Append one 32-bit integer to a byte buffer in VTK big-endian order.
    pure subroutine pack_big_endian_int32(value, bytes, offset)
        integer(int32), intent(in) :: value
        integer(int8), intent(inout), contiguous :: bytes(:)
        integer, intent(in) :: offset

        integer :: byte

        do byte = 1, 4
            bytes(offset + byte) = int(ibits(value, 8 * (4 - byte), 7), int8)
            if (btest(value, 8 * (4 - byte) + 7)) bytes(offset + byte) = ibset(bytes(offset + byte), 7)
        end do
    end subroutine pack_big_endian_int32

    !> Append one IEEE 64-bit real to a byte buffer in VTK big-endian order.
    pure subroutine pack_big_endian_real64(value, bytes, offset)
        real(real64), intent(in) :: value
        integer(int8), intent(inout), contiguous :: bytes(:)
        integer, intent(in) :: offset

        integer :: byte
        integer(int64) :: bits

        bits = transfer(value, 0_int64)
        do byte = 1, 8
            bytes(offset + byte) = int(ibits(bits, 8 * (8 - byte), 7), int8)
            if (btest(bits, 8 * (8 - byte) + 7)) bytes(offset + byte) = ibset(bytes(offset + byte), 7)
        end do
    end subroutine pack_big_endian_real64
end module forcad_core_export
