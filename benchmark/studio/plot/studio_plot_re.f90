!> Pattern matching for compiler identification, version extraction, and flag filtering.
module studio_plot_re
    use studio_plot_str, only: to_lower
    implicit none
    private

    character(len=3), parameter :: U_EMDASH = achar(226)//achar(128)//achar(148)

    public :: extract_version, detect_compiler, filter_display_flags

contains

    pure logical function is_digit(ch)
        character(len=1), intent(in) :: ch
        is_digit = (ch >= "0" .and. ch <= "9")
    end function is_digit

    pure logical function is_ver_char(ch)
        character(len=1), intent(in) :: ch
        is_ver_char = (ch >= "0" .and. ch <= "9") .or. &
                      (ch >= "a" .and. ch <= "z") .or. &
                      (ch >= "A" .and. ch <= "Z") .or. &
                      ch == "_" .or. ch == "." .or. ch == "-"
    end function is_ver_char

    subroutine extract_version(text, ver)
        character(len=*), intent(in) :: text
        character(len=64), intent(out) :: ver
        integer :: i, j, k, n
        logical :: found_dot

        ver = ""
        n = len_trim(text)
        i = 1
        do while (i <= n)
            if (is_digit(text(i:i))) then
                j = i
                do while (j <= n .and. is_digit(text(j:j)))
                    j = j + 1
                end do
                found_dot = (j < n .and. text(j:j) == "." .and. is_digit(text(j+1:j+1)))
                if (found_dot) then
                    k = j + 1
                    do while (k <= n .and. is_ver_char(text(k:k)))
                        k = k + 1
                    end do
                    ver = text(i:k-1)
                    return
                end if
                i = j
            else
                i = i + 1
            end if
        end do
    end subroutine extract_version

    subroutine detect_compiler(description, options, name, version)
        character(len=*), intent(in) :: description, options
        character(len=64), intent(out) :: name, version
        character(len=512) :: low
        integer :: p, p2, p3, sp

        call extract_version(description, version)
        low = to_lower(trim(description))

        if (index(low, "nvidia") > 0 .and. index(low, "flang") > 0) then
            name = "NVIDIA"
            p = index(options, "/hpc_sdk/")
            if (p > 0) then
                p2 = index(options(p+9:), "/")
                if (p2 > 0) then
                    p2 = p + 9 + p2
                    p3 = index(options(p2:), "/compilers/")
                    if (p3 > 1) then
                        version = options(p2:p2+p3-2)
                        return
                    end if
                end if
            end if
            version = "Flang "//trim(version)
            return
        end if

        if (index(low, "gcc") > 0 .or. index(low, "gfortran") > 0) then
            name = "GNU Fortran"
        else if (index(low, "intel") > 0) then
            name = "Intel ifx"
        else if (index(low, "flang") > 0) then
            name = "LLVM Flang"
        else if (index(low, "lfortran") > 0) then
            name = "LFortran"
        else if (index(low, "nvfortran") > 0 .or. index(low, "nvidia") > 0) then
            name = "NVIDIA"
        else
            sp = index(trim(adjustl(description)), " ")
            if (sp > 1) then
                name = adjustl(description(1:sp-1))
            else
                name = adjustl(description)
            end if
        end if
    end subroutine detect_compiler

    subroutine filter_display_flags(options, out_flags)
        character(len=*), intent(in) :: options
        character(len=1024), intent(out) :: out_flags
        integer :: i, j, k, n, m
        character(len=256) :: tok, next_tok

        out_flags = ""
        n = len_trim(options)
        i = 1
        do while (i <= n)
            do while (i <= n .and. options(i:i) <= " ")
                i = i + 1
            end do
            if (i > n) exit
            j = i
            do while (j <= n .and. options(j:j) > " ")
                j = j + 1
            end do
            tok = options(i:j-1)
            i = j

            ! Handle two-token "-fp-model <mode>"
            if (trim(tok) == "-fp-model") then
                k = i
                do while (k <= n .and. options(k:k) <= " ")
                    k = k + 1
                end do
                if (k <= n) then
                    m = k
                    do while (m <= n .and. options(m:m) > " ")
                        m = m + 1
                    end do
                    next_tok = options(k:m-1)
                    tok = trim(tok)//" "//trim(next_tok)
                    i = m
                end if
            end if

            if (flag_matches(trim(tok))) then
                if (len_trim(out_flags) == 0) then
                    out_flags = trim(tok)
                else
                    out_flags = trim(out_flags)//" "//trim(tok)
                end if
            end if
        end do

        if (len_trim(out_flags) == 0) out_flags = U_EMDASH
    end subroutine filter_display_flags

    pure logical function flag_matches(tok)
        character(len=*), intent(in) :: tok
        integer :: i, l
        character(len=16), parameter :: prefixes(20) = [ &
            "-O        ", "/O        ", "-g        ", "-ipo      ", "-flto     ", &
            "-march    ", "-mcpu     ", "-mtune    ", "-K        ", "-fast     ", &
            "--fast    ", "-fp-      ", "/fp:      ", "-ffp-     ", "-ffast-   ", &
            "--no-fast-", "-mp       ", "-fopenmp  ", "-qopenmp  ", "/Qopenmp  " ]
        flag_matches = .false.
        do i = 1, size(prefixes)
            l = len_trim(prefixes(i))
            if (len(tok) >= l) then
                if (tok(1:l) == prefixes(i)(1:l)) then
                    flag_matches = .true.
                    return
                end if
            end if
        end do
    end function flag_matches

end module studio_plot_re
