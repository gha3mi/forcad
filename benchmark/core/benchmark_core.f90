program benchmark_core
    use, intrinsic :: iso_fortran_env, only: int64, real64, compiler_version, error_unit
    use benchmark_core_timing, only: measurement
    use benchmark_core_geometry, only: construction, evaluation, measures, edit_patch, fitting, projection, export_geometry
    use benchmark_core_rays, only: rays
    use benchmark_core_mesh, only: assembly, mesh_volume, mesh_multipatch
    use benchmark_core_analysis, only: sensitivity, poisson, regeneration, result_fields
    use benchmark_io, only: argument, benchmark_arguments, default_csv, quoted
    use benchmark_metadata, only: forcad_version, omp_threads, compiler_flags
    use benchmark_statistics, only: percentiles
    implicit none(type, external)

    type :: workload
        character(24) :: name, category, unit
    end type workload

    type(workload), parameter :: cases(*) = [ &
                                 workload("revolve", "construction", "operations"), &
                                 workload("extrude", "construction", "operations"), &
                                 workload("sweep", "construction", "operations"), &
                                 workload("loft", "construction", "operations"), &
                                 workload("evaluate-curve", "evaluation", "points"), &
                                 workload("evaluate-surface", "evaluation", "points"), &
                                 workload("evaluate-volume", "evaluation", "points"), &
                                 workload("tangent-curve", "derivatives", "points"), &
                                 workload("derivative-surface", "derivatives", "points"), &
                                 workload("derivative-volume", "derivatives", "points"), &
                                 workload("length", "measure", "integrals"), &
                                 workload("area", "measure", "integrals"), &
                                 workload("volume", "measure", "integrals"), &
                                 workload("annulus-height", "measure", "quadrature points"), &
                                 workload("refine", "editing", "operations"), &
                                 workload("coarsen", "editing", "operations"), &
                                 workload("split-section", "editing", "operations"), &
                                 workload("fit-curve-bspline", "fitting", "points"), &
                                 workload("fit-curve-nurbs", "fitting", "points"), &
                                 workload("fit-surface-bspline", "fitting", "points"), &
                                 workload("fit-surface-nurbs", "fitting", "points"), &
                                 workload("fit-volume-bspline", "fitting", "points"), &
                                 workload("fit-volume-nurbs", "fitting", "points"), &
                                 workload("nearest-grid", "projection", "queries"), &
                                 workload("project-surface", "projection", "queries"), &
                                 workload("locate-volume", "projection", "queries"), &
                                 workload("prepare-spans", "rays", "spans"), &
                                 workload("evaluate-reference", "rays", "points"), &
                                 workload("evaluate-prepared", "rays", "points"), &
                                 workload("ray-first", "rays", "rays"), &
                                 workload("ray-any", "rays", "rays"), &
                                 workload("ray-miss", "rays", "rays"), &
                                 workload("assembly", "multipatch", "patches"), &
                                 workload("mesh-volume", "mesh", "cells"), &
                                 workload("mesh-multipatch", "mesh", "cells"), &
                                 workload("regenerate", "design", "features"), &
                                 workload("sensitivity", "design", "quadrature points"), &
                                 workload("field-fem", "fields", "points"), &
                                 workload("field-iga", "fields", "points"), &
                                 workload("field-series", "fields", "nodes"), &
                                 workload("field-record", "fields", "nodes"), &
                                 workload("field-solver", "fields", "nodes"), &
                                 workload("iga-assembly", "iga", "elements"), &
                                 workload("iga-solve", "iga", "free DOFs"), &
                                 workload("iga-sine", "iga", "free DOFs"), &
                                 workload("export-iges", "exchange", "bytes"), &
                                 workload("export-vtk", "exchange", "bytes")]
    character(:), allocatable :: filter, size_name, option, value, csv, metadata, args
    integer :: scale, repeats, arg, index_case, io, unit, matched
    integer(int64) :: clock_rate
    logical :: failed

    filter = "all"
    size_name = "small"
    csv = ""
    repeats = 5
    arg = 1
    do while (arg <= command_argument_count())
        option = argument(arg)
        select case (option)
        case ("--help", "-h")
            print "(a)", "ForCAD Core | Geometry and analysis benchmarks", "", &
                "Usage", "  benchmark-core [--case NAME] [--size small|medium|large] [--repeat N] [--csv FILE]", "", &
                "Run all in-memory cases by default. Choose a group or case below.", &
                "Defaults are small, 5 repeats and build/benchmark/core/<compiler>.csv.", &
                "The exchange group creates temporary export files in the current directory.", "", &
                "Group           Case                      Work unit"
            do index_case = 1, size(cases)
                print "(a,t17,a,t43,a)", trim(cases(index_case)%category), trim(cases(index_case)%name), &
                    trim(cases(index_case)%unit)
            end do
            stop
        case ("--case", "--size", "--csv", "--repeat")
            arg = arg + 1
            if (arg > command_argument_count()) error stop "Missing option value"
            value = argument(arg)
            select case (option)
            case ("--case")
                filter = value
            case ("--size")
                size_name = value
            case ("--csv")
                csv = value
                if (len(csv) == 0) error stop "Missing CSV filename"
            case ("--repeat")
                if (len(value) == 0 .or. verify(value, "0123456789") /= 0) error stop "Expected positive repeat count"
                read (value, *, iostat=io) repeats
                if (io /= 0 .or. repeats < 1) error stop "Expected positive repeat count"
            case default
                error stop "Unknown option value"
            end select
        case default
            error stop "Unknown option (see --help)"
        end select
        arg = arg + 1
    end do
    select case (size_name)
    case ("small")
        scale = 1
    case ("medium")
        scale = 2
    case ("large")
        scale = 4
    case default
        error stop "Unknown size (see --help)"
    end select
    call system_clock(count_rate=clock_rate)
    if (clock_rate <= 0) error stop "A wall clock is required"
    metadata = quoted(compiler_version())//","//quoted(compiler_flags())//","//quoted(forcad_version())// &
               ","//quoted(omp_threads())
    args = quoted(benchmark_arguments())
    matched = count([(selected(cases(index_case)), index_case=1, size(cases))])
    if (matched == 0) error stop "Unknown case or group (see --help)"
    if (len(csv) == 0) csv = default_csv("core")
    open (newunit=unit, file=csv, status="new", action="write", iostat=io)
    if (io /= 0) error stop "Cannot create "//csv//". Choose a new CSV file."
    write (unit, "(a)") "compiler,options,forcad_version,omp_num_threads,rep,arguments,repeats,size,category,case,unit,"// &
        "batch,work,seconds,units_per_second,max_error,rms_error,tolerance,passed,geometry_bytes,scratch_bytes,"// &
        "iterations,subdivisions"
    print "(a)", compiler_version(), "size="//size_name//"  OMP_NUM_THREADS="//omp_threads()
    print "(a21,1x,a10,2x,a17,3(1x,a13),2(1x,a11),2x,a)", "Case                 ", "Work", "Unit             ", &
        "Median ms", "Min ms", "Max ms", "Units/s", "Error", "Check"
    failed = .false.
    do index_case = 1, size(cases)
        if (selected(cases(index_case))) call report(cases(index_case))
    end do
    close (unit)
    print "(a)", "Results saved to "//csv
    if (failed) error stop "Benchmark accuracy check failed"
contains

    logical function selected(item)
        type(workload), intent(in) :: item
        selected = filter == item%name .or. filter == item%category .or. &
                   (filter == "all" .and. item%category /= "exchange")
    end function selected

    subroutine sample(item, m)
        type(workload), intent(in) :: item
        type(measurement), intent(out) :: m
        associate (name => item%name)
            select case (item%category)
            case ("construction")
                call construction(name, m)
            case ("evaluation", "derivatives")
                call evaluation(name, scale, m)
            case ("measure")
                call measures(name, m)
            case ("editing")
                call edit_patch(name, scale, m)
            case ("fitting")
                call fitting(name, scale, m)
            case ("projection")
                call projection(name, scale, m)
            case ("rays")
                call rays(name, scale, m)
            case ("multipatch")
                call assembly(scale, m)
            case ("mesh")
                if (name == "mesh-volume") then
                    call mesh_volume(scale, m)
                else
                    call mesh_multipatch(scale, m)
                end if
            case ("design")
                if (name == "regenerate") then
                    call regeneration(scale, m)
                else
                    call sensitivity(m)
                end if
            case ("fields")
                call result_fields(name, scale, m)
            case ("iga")
                call poisson(name, scale, m)
            case ("exchange")
                call export_geometry(name, scale, m)
            case default
                error stop "Unregistered benchmark group"
            end select
        end associate
        if (m%work < 1 .or. m%checks < 1) error stop "Missing benchmark workload or correctness check"
    end subroutine sample

    subroutine report(item)
        type(workload), intent(in) :: item
        type(measurement) :: m
        real(real64) :: times(repeats), latency(3), worst, sample_error, one_run, rms
        integer(int64) :: start, finish, ticks
        integer :: batch, i, j
        logical :: ok

        ! Calibrate short operations, limiting both timed work and untimed fixture creation.
        call system_clock(start)
        call sample(item, m)
        call system_clock(finish)
        one_run = real(max(1_int64, finish - start), real64)/clock_rate
        batch = max(1, ceiling(min(0.01_real64/one_run, 0.0005_real64*clock_rate/max(1_int64, m%ticks))))
        if (m%error > m%tolerance) error stop "Warm-up failed for "//trim(item%name)
        worst = 0
        do i = 1, repeats
            ticks = 0
            sample_error = 0
            rms = 0
            do j = 1, batch
                call sample(item, m)
                ticks = ticks + m%ticks
                sample_error = max(sample_error, m%error)
                rms = rms + m%sum_squares/max(1, m%checks)
            end do
            if (ticks <= 0) error stop "Insufficient timer resolution"
            times(i) = real(ticks, real64)/clock_rate/batch
            worst = max(worst, sample_error)
            write (unit, "(*(g0,:,','))") metadata, i, args, repeats, size_name, trim(item%category), trim(item%name), &
                trim(item%unit), batch, m%work, times(i), m%work/times(i), sample_error, sqrt(rms/batch), &
                m%tolerance, sample_error <= m%tolerance, m%geometry_bytes, m%scratch_bytes, m%iterations, m%subdivisions
        end do
        latency = percentiles(times)
        ok = worst <= m%tolerance
        failed = failed .or. .not. ok
        write (*, "(a21,1x,i10,2x,a17,3(1x,f13.5),2(1x,es11.3),2x,a)") item%name, m%work, item%unit, &
            1000*latency(1), 1000*minval(times), 1000*maxval(times), m%work/latency(1), worst, trim(merge("PASS", "FAIL", ok))
        if (.not. ok) write (error_unit, "(2a,es12.4)") trim(item%name), " exceeded tolerance ", m%tolerance
    end subroutine report
end program benchmark_core
