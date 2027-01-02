!> Minimal RFC-4180 CSV line parser and UTF-8 BOM helper.
module plot_csv
    use plot_cli, only: fail
    implicit none(type, external)
    private

    public :: parse_csv_line, strip_utf8_bom

contains

    subroutine strip_utf8_bom(line)
        character(len=16384), intent(inout) :: line
        if (len_trim(line) >= 3) then
            if (iachar(line(1:1)) == 239 .and. &
                iachar(line(2:2)) == 187 .and. &
                iachar(line(3:3)) == 191) then
                line = line(4:)
            end if
        end if
    end subroutine strip_utf8_bom

    subroutine parse_csv_line(line, fields, n_fields)
        character(len=*), intent(in) :: line
        character(len=4096), intent(out) :: fields(:)
        integer, intent(out) :: n_fields
        integer :: i, nlen, pos
        logical :: in_quotes
        character(len=1) :: ch

        n_fields = 1
        fields(1) = ""
        pos = 0
        in_quotes = .false.
        nlen = len_trim(line)

        ! Strip trailing CR if present
        if (nlen > 0) then
            if (iachar(line(nlen:nlen)) == 13) nlen = nlen - 1
        end if

        i = 1
        do while (i <= nlen)
            ch = line(i:i)
            if (in_quotes) then
                if (ch == '"') then
                    if (i == nlen) then
                        in_quotes = .false.
                    else if (line(i + 1:i + 1) == '"') then
                        pos = pos + 1
                        if (pos > len(fields(n_fields))) call fail("CSV field too long")
                        fields(n_fields) (pos:pos) = '"'
                        i = i + 2
                        cycle
                    else
                        in_quotes = .false.
                    end if
                else
                    pos = pos + 1
                    if (pos > len(fields(n_fields))) call fail("CSV field too long")
                    fields(n_fields) (pos:pos) = ch
                end if
            else
                if (ch == '"') then
                    in_quotes = .true.
                else if (ch == ",") then
                    n_fields = n_fields + 1
                    if (n_fields > size(fields)) call fail("CSV row has too many columns")
                    fields(n_fields) = ""
                    pos = 0
                else
                    pos = pos + 1
                    if (pos > len(fields(n_fields))) call fail("CSV field too long")
                    fields(n_fields) (pos:pos) = ch
                end if
            end if
            i = i + 1
        end do
        if (in_quotes) call fail("Unterminated quoted CSV field")
    end subroutine parse_csv_line

end module plot_csv
