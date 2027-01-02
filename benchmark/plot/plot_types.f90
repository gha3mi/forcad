!> The plotter keeps compact per-configuration summaries for each compiler build.
module plot_types
    use, intrinsic :: iso_fortran_env, only: dp => real64, i64 => int64
    implicit none(type, external)
    private
    public :: settings_t, run_t, comparison_t, stage_count, stage_names, motions, append_run

    character(*), parameter :: motions(*) = [character(13) :: "Fit / orbit", "Fit / zoom", "Close / orbit", "Close / zoom"]
    character(*), parameter :: stage_names(*) = [character(16) :: &
        "Mesh projection", "CAD projection", "Geometry setup", "Rasterization", "Overlays", "Other rendering", &
        "Initialization", "Faces", "Lines", "Resolve", "Grid coverage", "Grid shading"]
    integer, parameter :: stage_count = size(stage_names)

    type :: settings_t
        character(1024) :: project = ""
        character(1024) :: setting_label = ""
        character(32) :: project_id = ""
        character(64) :: forcad_version = ""
        character(32) :: omp_num_threads = ""
        integer :: width = 0, height = 0
        integer :: visible_curves = 0, visible_surfaces = 0, visible_volumes = 0
        integer :: mesh_visible = 0
        integer :: repeats = 0, frames_per_action = 0, samples_per_pixel = 0
        real(dp) :: spacing = 0.0_dp, tolerance = 0.0_dp, target_fps = 0.0_dp
        integer :: adaptive = 0, refinement_mib = 0
        character(32) :: environment_id = "none"
    end type settings_t

    type :: run_t
        type(settings_t) :: settings
        character(5) :: geometry = ""
        character(256) :: compiler = ""
        character(4096) :: options = ""
        character(64) :: name = "", version = "", id = "", category = ""
        character(1024) :: label = ""
        character(:), allocatable :: arguments, signature
        character(24) :: unit = ""
        integer(i64) :: work = 0, queries = 0
        integer :: threads = 0
        real(dp) :: values(17) = -1, minimum(17) = -1, maximum(17) = -1
        logical :: present_view(2) = .false., profiled = .false.
        real(dp) :: scale(2) = 0, peak = 0, fps(4) = 0, low(4) = 0, high(4) = 0, latency(3) = 0, stage(stage_count) = 0
        integer :: samples(2) = [huge(1), 0], step(2) = [huge(1), 0]
        integer(i64) :: points(2) = 0, quads(2) = 0
    end type run_t

    type :: comparison_t
        type(run_t), allocatable :: run(:)
        integer, allocatable :: at(:, :) ! build, configuration -> index in run
        character(:), allocatable :: project
        logical :: show(4) = .false.
        integer :: frames = 0
    end type comparison_t

contains

    subroutine append_run(runs, nruns, item)
        type(run_t), allocatable, intent(inout) :: runs(:)
        integer, intent(inout) :: nruns
        type(run_t), intent(in) :: item
        type(run_t), allocatable :: grown(:)

        if (.not. allocated(runs)) allocate (runs(1))
        if (nruns == size(runs)) then
            allocate (grown(max(1, 2*nruns)))
            grown(:nruns) = runs
            call move_alloc(grown, runs)
        end if
        nruns = nruns + 1
        runs(nruns) = item
    end subroutine append_run

end module plot_types
