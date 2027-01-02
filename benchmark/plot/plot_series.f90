!> Read one complete Core or headless Render run, retaining one case of repeats at a time.
module plot_series
    use, intrinsic :: iso_fortran_env, only: real64, int64, iostat_end
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
    use plot_types, only: run_t, append_run
    use plot_csv, only: parse_csv_line, strip_utf8_bom
    use plot_str, only: parse_int, parse_i64, parse_real
    use plot_cli, only: fail
    use benchmark_statistics, only: percentiles
    implicit none(type, external)
    private

    public :: read_series

contains

    subroutine read_series(path, component, runs, nruns)
        character(*), intent(in) :: path, component
        type(run_t), allocatable, intent(inout) :: runs(:)
        integer, intent(inout) :: nruns
        character(*), parameter :: metadata = "compiler,options,forcad_version,omp_num_threads,rep,arguments,repeats,"
        character(*), parameter :: core = metadata//"size,category,case,unit,batch,work,seconds,units_per_second,"// &
            "max_error,rms_error,tolerance,passed,geometry_bytes,scratch_bytes,iterations,subdivisions"
        character(*), parameter :: render = metadata//"width,height,grid,quads,spp,bounces,area_samples,seed,threads,"// &
            "packet,index_bytes,build_s,refit_s,queries,query_s,sampling_s,primary_samples,primary_samples_per_s,"// &
            "mean_rgb,max_spp,area_budget,pilot,error_ppm,stratified,filter_s,filter,bytes_per_pixel,"// &
            "geometry,workload,spans,prepare_s,shadow_s,depth_max,normal_deg,mask_errors,unresolved,"// &
            "projection_error_px,emission_error,background_error,exposure_error,reference_id"
        character(*), parameter :: raw = render//",rms,max_abs,mean_bias"
        character(*), parameter :: filtered = raw//",filtered_rms,filtered_max_abs,filtered_mean_bias"
        character(16384) :: line
        character(4096), allocatable :: fields(:)
        character(:), allocatable :: signature, id, first_size
        integer :: file, io, count, columns, rep, start, repeats, i
        logical :: has_reference, has_filtered
        integer(int64) :: bytes
        real(real64), allocatable :: samples(:, :)
        type(run_t) :: item

        open (newunit=file, file=path, status="old", action="read", iostat=io)
        if (io /= 0) call fail("Cannot open "//path)
        inquire (unit=file, size=bytes)
        read (file, "(a)", iostat=io) line
        if (io /= 0) call fail("Empty file "//path)
        call strip_utf8_bom(line)
        if (index(line, achar(13)) > 0) line = line(:index(line, achar(13)) - 1)
        has_filtered = line == filtered
        has_reference = has_filtered .or. line == raw
        if (component == "core") then
            if (line /= core) call fail(path//": invalid Core header")
        else if (component /= "render" .or. (line /= render .and. .not. has_reference)) then
            call fail(path//": invalid Render header")
        end if
        allocate (fields(54))
        call parse_csv_line(line, fields, columns)

        start = nruns
        first_size = ""
        do
            read (file, "(a)", iostat=io) line
            if (io == iostat_end) exit
            if (io /= 0) call fail(path//": read error")
            if (len_trim(line) == 0) cycle
            call parse_csv_line(line, fields, count)
            if (count /= columns) call fail(path//": malformed CSV row")
            call parse_int(fields(5), rep, path)
            call parse_int(fields(7), repeats, path)
            if (rep < 1 .or. rep > repeats .or. repeats > bytes/columns) call fail(path//": invalid repeat index")
            if (nruns == start) then
                item%compiler = trim(fields(1))
                item%options = trim(fields(2))
                item%settings%forcad_version = trim(fields(3))
                item%settings%omp_num_threads = trim(fields(4))
                item%arguments = trim(fields(6))
                item%settings%repeats = repeats
                first_size = trim(fields(8))
                if (min(len_trim(fields(1)), len_trim(fields(3)), len_trim(fields(4)), len(first_size)) == 0) then
                    call fail(path//": incomplete metadata")
                end if
                allocate (samples(repeats, size(item%values)))
                id = ""
            end if
            if (fields(1) /= item%compiler .or. fields(2) /= item%options .or. fields(3) /= item%settings%forcad_version .or. &
                fields(4) /= item%settings%omp_num_threads .or. fields(6) /= item%arguments .or. &
                repeats /= item%settings%repeats .or. fields(8) /= first_size) call fail(path//": inconsistent metadata")

            if (component == "core") then
                item%category = trim(fields(9))
                item%id = trim(fields(10))
                item%unit = trim(fields(11))
                if (min(len_trim(item%id), len_trim(item%category), len_trim(item%unit)) < 1) call fail(path//": blank case")
                if (item%category /= fields(9) .or. item%id /= fields(10) .or. item%unit /= fields(11)) then
                    call fail(path//": overlong case metadata")
                end if
                call parse_i64(fields(13), item%work, path)
                signature = settings([8, 9, 10, 11, 13])
            else
                item%category = "Render"
                item%id = "render"
                if (fields(35) /= "quads" .and. fields(35) /= "nurbs") call fail(path//": invalid geometry")
                if (nruns == start) item%geometry = trim(fields(35))
                if (item%geometry /= fields(35)) call fail(path//": inconsistent geometry")
                if (fields(36) /= "canopy" .and. fields(36) /= "native" .and. fields(36) /= "annulus") then
                    call fail(path//": unknown fixture")
                end if
                item%unit = trim(fields(36))
                call parse_int(fields(8), item%settings%width, path)
                call parse_int(fields(9), item%settings%height, path)
                call parse_i64(fields(11), item%work, path)
                if (item%unit == "annulus" .and. item%geometry == "nurbs") then
                    if (item%work /= 0) call fail(path//": expected a pure CAD annulus")
                    call parse_i64(fields(37), item%work, path)
                end if
                call parse_int(fields(27), item%settings%samples_per_pixel, path)
                call parse_i64(fields(21), item%queries, path)
                call parse_int(fields(16), item%threads, path)
                signature = settings([8, 9, 10, 13, 14, 15, 16, 17, 21, 27, 28, 29, 30, 31, 33, 36])
                if (has_reference) signature = signature//"|"//trim(fields(48))
            end if
            if (item%work <= 0) call fail(path//": empty workload")
            if (id /= item%id) then
                if (nruns > start) call finish_case()
                id = trim(item%id)
                do i = start + 1, nruns
                    if (runs(i)%id == id) call fail(path//": duplicate case "//id)
                end do
                item%label = id
                item%signature = signature
                call append_run(runs, nruns, item)
                samples = -1
            end if
            if (signature /= item%signature) call fail(path//": inconsistent workload for "//id)
            if (samples(rep, 1) >= 0) call fail(path//": duplicate repetition for "//id)
            if (component == "core") then
                call core_row()
            else
                call render_row()
            end if
            if (.not. all(ieee_is_finite(samples(rep, :)))) call fail(path//": nonfinite metric")
        end do
        close (file)
        if (nruns == start) call fail(path//": no measurements")
        call finish_case()

    contains

        function settings(indices) result(key)
            integer, intent(in) :: indices(:)
            character(:), allocatable :: key
            integer :: j

            key = trim(fields(4))//"|"//trim(fields(7))
            do j = 1, size(indices)
                key = key//"|"//trim(adjustl(fields(indices(j))))
            end do
        end function settings

        subroutine finish_case()
            real(real64) :: summary(3)
            integer :: j

            if (any(samples(:, 1) < 0)) call fail(path//": incomplete repetitions for "//id)
            associate (run => runs(nruns))
                run%minimum = minval(samples, dim=1)
                run%maximum = maxval(samples, dim=1)
                do j = 1, size(samples, 2)
                    summary = percentiles(samples(:, j))
                    run%values(j) = summary(1)
                end do
            end associate
        end subroutine finish_case

        subroutine core_row()
            real(real64) :: seconds, rate, worst, rms, tolerance
            integer :: batch

            call parse_int(fields(12), batch, path)
            call parse_real(fields(14), seconds, path)
            call parse_real(fields(15), rate, path)
            call parse_real(fields(16), worst, path)
            call parse_real(fields(17), rms, path)
            call parse_real(fields(18), tolerance, path)
            if (.not. all(ieee_is_finite([seconds, rate, worst, rms, tolerance]))) call fail(path//": nonfinite Core result")
            if (batch < 1 .or. min(seconds, rate) <= 0 .or. min(worst, rms) < 0 .or. max(worst, rms) > tolerance .or. &
                adjustl(fields(19)) /= "T") call fail(path//": invalid result for "//id)
            samples(rep, 1:2) = [1000*seconds, rate]
        end subroutine core_row

        subroutine render_row()
            integer, parameter :: counts(*) = [10, 12, 13, 14, 15, 16, 17, 18, 21, 24, 28, 29, 30, 34, 37, 42, 43]
            integer, parameter :: measurements(*) = [19, 20, 22, 23, 25, 26, 32, 38, 39, 40, 41, 44, 45, 46, &
                                                      47, 49, 50, 51, 52, 53, 54]
            integer(int64) :: number(43)
            real(real64) :: values(54)
            integer :: j, column
            logical :: filtering

            ! Keep the CSV indices, including the optional reference and filter columns.
            do j = 1, size(counts)
                column = counts(j)
                call parse_i64(fields(column), number(column), path)
                if (number(column) < 0) call fail(path//": negative Render count")
            end do
            if (any(number([10, 12, 16, 17, 18, 21, 24, 34]) == 0)) call fail(path//": empty Render workload")
            if (min(item%settings%width, item%settings%height) < 1 .or. number(12) > item%settings%samples_per_pixel) then
                call fail(path//": invalid image settings")
            end if
            if (adjustl(fields(31)) /= "T" .and. adjustl(fields(31)) /= "F") call fail(path//": invalid stratification")
            filtering = adjustl(fields(33)) == "T"
            if (.not. filtering .and. adjustl(fields(33)) /= "F") call fail(path//": invalid filter")
            if (has_reference .and. (filtering .neqv. has_filtered)) call fail(path//": inconsistent reference data")

            do j = 1, size(measurements)
                column = measurements(j)
                if (column > columns) exit
                call parse_real(fields(column), values(column), path)
                if (.not. ieee_is_finite(values(column))) call fail(path//": nonfinite Render measurement")
                if (column /= 51 .and. column /= 54 .and. values(column) < 0) call fail(path//": negative Render measurement")
            end do
            if (any(values([19, 20, 22, 23, 25]) <= 0)) call fail(path//": invalid Render timing")
            samples(rep, 1:4) = 1000*values([19, 20, 22, 23])
            if (filtering) samples(rep, 5) = 1000*values(32)
            samples(rep, 6:7) = [values(25), real(number(21), real64)/values(22)]/1.0e6_real64
            if (number(43) /= 0) call fail(path//": unresolved visibility")
            if ((item%geometry == "nurbs") .neqv. (number(37) > 0)) call fail(path//": invalid span count")
            samples(rep, 12) = real(number(18), real64)/1024
            if (item%unit == "canopy" .or. item%unit == "annulus") then
                if (min(values(38), values(39)) <= 0) call fail(path//": missing CAD timings")
                samples(rep, 13:16) = [1000*values(38), real(number(21), real64)/values(39)/1.0e6_real64, values(40:41)]
            end if
            if (item%unit == "annulus") then
                if (number(42) > int(item%settings%width, int64)*item%settings%height) call fail(path//": invalid mask count")
                if (item%geometry == "nurbs" .and. number(42) /= 0) call fail(path//": incorrect direct silhouette")
                samples(rep, 17) = real(number(42), real64)
            end if
            if (any(values(44:47) > [1.0e-10_real64, 1.0e-7_real64, 1.0e-7_real64, 1.0e-12_real64])) then
                call fail(path//": analytical render check failed")
            end if
            if (has_reference .neqv. (len_trim(fields(48)) == 32)) call fail(path//": incorrect reference ID")
            if (has_reference) samples(rep, 8:9) = values(49:50)
            if (has_filtered) samples(rep, 10:11) = values(52:53)
        end subroutine render_row
    end subroutine read_series
end module plot_series
