!> Own the isolated Qt session, and keep native workspace instrumentation
!> separate from the benchmark driver and the public Studio API.
module benchmark_studio_session
    use, intrinsic :: iso_fortran_env, only: compiler_version, error_unit, int64, dp => real64
    use, intrinsic :: iso_c_binding, only: c_int, c_int64_t
    use qt, only: QApplication_processEvents, QCoreApplication_sendEvent, QThread_msleep, &
                  QTemporaryDir, QDir_exists, QDir_mkpath, QMouseEvent, QWheelEvent, QEvent_MouseMove, Qt_RightButton, &
                  Qt_NoButton, QEvent_MouseButtonPress, QEvent_MouseButtonRelease, Qt_LeftButton, QTreeWidgetItem
    use forcad_studio, only: application, document, target, selection
    use forcad_studio_application, only: application_workspace
    use forcad_studio_state, only: studio_t, scene_patch_drawn
    use forcad_studio_project_view, only: restore_project_view
    use forcad_studio_display_cache, only: viewport_events
    use forcad_studio_ui, only: has_visible_meshes, invoke_command
    use forcad_studio_commands, only: viewport_shaded, select_tool_command, mesh_pick_command, clear_selection_command, &
                                      control_net_layer_command, physical_knots_command, world_grid_command
    use forcad_studio_viewport_camera, only: frame_workspace_scene, viewport_navigation_active, workspace_view_hit
    use forcad_studio_project_tree, only: project_target_row
    use forcad_studio_platform_files, only: current_directory, open_regular, copy_open_file, close_file, &
                                            resolved_file_path, &
                                            last_path_separator
    use forcad_studio_ai_system, only: set_process_environment
    use forcad_render, only: projection_cylindrical, projection_spherical, projection_uvw, render_settings, &
                             default_mapping
    use benchmark_studio_results, only: results_case
    use benchmark_studio_options, only: benchmark_options, integer_text, output_folder
    use benchmark_io, only: default_csv, quoted, benchmark_arguments
    use benchmark_metadata, only: forcad_version, omp_threads, compiler_flags, input_id
    implicit none(type, external)
    private
    public :: benchmark_peak_bytes

    interface
        integer(c_int64_t) function benchmark_peak_bytes() bind(C)
            import c_int64_t
            implicit none(type, external)
        end function benchmark_peak_bytes
    end interface

    integer, parameter, public :: frames = 9, columns = 9, rows = 6

    type, public :: studio_session
        type(benchmark_options) :: options
        type(results_case) :: results
        type(application) :: studio
        type(studio_t), pointer, private :: scene => null()
        type(document), pointer, private :: doc => null()
        type(QTemporaryDir) :: directory
        character(:), allocatable :: snapshot, project_name, setting_label, csv_prefix, csv_suffix, csv_flags
        character(32) :: project_id, environment_id
        character(:), allocatable :: threads
        real(dp) :: camera(5), start_scale, settle_ms, pick_us, open_ms, max_settle_event_ms
        integer(int64) :: rate
        integer :: patches(3), width, height, still_samples, unit, stage_unit, interaction_unit
        logical :: mesh_visible
    contains
        procedure :: initialize
        procedure :: open_project
        procedure :: settle
        procedure :: interact
        procedure :: trace_still
        procedure :: check_viewport
        procedure :: mouse
        procedure :: measure_frame
        procedure :: save_frame
        procedure :: open_outputs
        procedure :: record
        procedure :: record_stages
        procedure :: fail
        procedure :: finish
        procedure, private :: apply_finish
        procedure, private :: add_environment
        procedure, private :: add_sources
        procedure, private :: prepare_stress
        procedure, private :: describe_project
        procedure, private :: stage_project
        procedure, private :: prepare_outputs
        procedure, private :: check_document
        procedure, private :: unavailable
        procedure, private :: identify_project
    end type studio_session

contains

    subroutine initialize(self)
        class(studio_session), intent(inout) :: self

        call system_clock(count_rate=self%rate)
        if (self%rate <= 0) error stop "A wall clock is required"
        self%threads = omp_threads()
        self%directory = QTemporaryDir()
        if (.not. self%directory%isValid()) error stop "Cannot create benchmark workspace"
        self%snapshot = ""
        if (self%options%results) then
            self%project_name = "Temperature plate"
            self%project_id = "plate-128x64-v1"
            call self%prepare_outputs()
        else if (.not. self%options%listing) then
            self%project_name = self%options%project(last_path_separator(self%options%project) + 1:)
            self%snapshot = self%directory%path()//"/"//self%project_name
            call self%stage_project()
            call self%prepare_outputs()
        end if
        if (set_process_environment("FORCAD_STUDIO_CONFIG_DIR", self%directory%path()//"/config") /= 0) then
            call self%fail("Cannot isolate Studio settings")
        end if
        if (set_process_environment("QT_QPA_PLATFORM", "offscreen") /= 0) then
            call self%fail("Cannot use the offscreen Qt platform")
        end if
        if (set_process_environment("QT_SCALE_FACTOR", "1") /= 0) call self%fail("Cannot set Qt display scale")
    end subroutine initialize

    subroutine stage_project(self)
        class(studio_session), intent(inout) :: self
        integer(c_int) :: input, rc
        character(:), allocatable :: path

        path = resolved_file_path(self%options%project)
        if (len(path) == 0) call self%fail("Cannot find project file")
        input = open_regular(current_directory, path)
        if (input < 0) call self%fail("Cannot open project file")
        rc = copy_open_file(input, self%snapshot)
        if (close_file(input) /= 0) rc = -1
        if (rc /= 0) call self%fail("Cannot copy project into the benchmark workspace")
    end subroutine stage_project

    subroutine identify_project(self)
        class(studio_session), intent(inout) :: self

        self%project_id = input_id(self%snapshot)
        if (len_trim(self%project_id) == 0) call self%fail("Cannot identify the staged project")
        self%environment_id = "none"
        if (len(self%options%panorama) > 0) then
            self%environment_id = input_id(self%options%panorama)
            if (len_trim(self%environment_id) == 0) call self%fail("Cannot identify the panorama")
        end if
    end subroutine identify_project

    subroutine prepare_outputs(self)
        class(studio_session), intent(inout) :: self
        logical :: exists

        if (len(self%options%interactions) > 0) then
            if (index(self%options%interactions, output_folder//"/") == 1) then
                if (.not. QDir_mkpath(output_folder)) call self%fail("Cannot create "//output_folder)
            end if
            if (.not. self%options%tracing) return
        end if
        ! Standalone profiling passes, including those started by the suite,
        ! only write the requested stage file.
        if (len(self%options%csv) == 0 .and. (len(self%options%suite) > 0 .or. len(self%options%stages) == 0)) then
            self%options%csv = default_csv("studio", self%options%geometry)
        end if
        if (len(self%options%stages) > 0 .and. self%options%stages == self%options%csv) then
            call self%fail("Choose separate files for --stages and --csv")
        end if
        if (index(self%options%csv, output_folder//"/") == 1 .or. &
            index(self%options%stages, output_folder//"/") == 1) then
            if (.not. QDir_mkpath(output_folder)) call self%fail("Cannot create "//output_folder)
        end if
        if (len(self%options%csv) == 0) return
        inquire (file=self%options%csv, exist=exists)
        if (exists) call self%fail(self%options%csv//" already exists. Choose a new output path.")
    end subroutine prepare_outputs

    subroutine open_project(self)
        class(studio_session), intent(inout) :: self
        logical :: finish_needed, lighting_needed
        integer(int64) :: before, after

        if (.not. self%options%results) call self%identify_project()
        call self%studio%initialize()
        if (self%studio%err%has_error()) call self%fail(self%studio%err%get_message())
        self%scene => application_workspace(self%studio)
        ! Fit against the workspace alone. Opening from Home also opens the Assistant,
        ! changing the camera scale and the screen coordinates used for picking.
        self%scene%home_active = .false.
        call self%scene%pages%setCurrentWidget(self%scene%workspace)
        call self%scene%window%resize(1536, 900)
        call system_clock(before)
        if (self%options%results) then
            call self%studio%new_project(self%directory%path())
        else
            call self%studio%open(self%snapshot)
        end if
        if (self%studio%err%has_error()) call self%fail(self%studio%err%get_message())
        ! A saved camera, cut or overlay must not change the benchmark scenario.
        if (allocated(self%scene%document%view)) then
            call restore_project_view(self%scene%viewport_settings)
            call frame_workspace_scene(self%scene)
        end if
        self%doc => self%studio%document()
        if (.not. associated(self%doc)) call self%fail(self%studio%err%get_message())
        associate (settings => self%options)
            if (settings%results) then
                call self%results%build(self%doc)
                call self%check_document()
                call self%studio%refresh()
                if (self%studio%err%has_error()) call self%fail(self%studio%err%get_message())
            end if
            if (len(settings%stress) > 0) call self%prepare_stress()
            finish_needed = settings%projection >= 0 .or. len(settings%light) > 0 .or. &
                            settings%reflection + settings%transmission > 0
            lighting_needed = settings%hdr .or. settings%sky .or. len(settings%panorama) > 0 .or. settings%source_count > 0
            if (finish_needed) call self%apply_finish()
            if (settings%hdr) self%scene%document%scene%light%hdr = .true.
            if (settings%sky .or. len(settings%panorama) > 0) call self%add_environment()
            if (settings%source_count > 0) call self%add_sources()
            if (finish_needed .or. lighting_needed .or. len(settings%stress) > 0) then
                call self%studio%refresh()
                if (self%studio%err%has_error()) call self%fail(self%studio%err%get_message())
            end if
            call self%studio%view%set_layers(geometry=.not. settings%meshes_only, meshes=settings%meshes, &
                                             render=settings%render .or. lighting_needed .or. finish_needed)
            call self%check_viewport()
            if (settings%meshes) then
                if (.not. has_visible_meshes(self%scene)) call self%unavailable("no visible meshes")
            end if
            call self%studio%view%set_nurbs(settings%geometry == "nurbs")
            call self%check_viewport()
            call self%studio%view%set_sampling(settings%quality%spacing, settings%quality%tolerance, &
                                               settings%quality%samples, settings%quality%render_samples, &
                                              settings%quality%adaptive, settings%quality%auto_fps, settings%quality%target_fps, &
                                              settings%quality%refinement_mib)
            call self%check_viewport()
            self%still_samples = self%studio%view%samples()
            self%scene%viewport_style = viewport_shaded
            self%scene%geometry_edges = .true.
            call self%describe_project()
            if (.not. settings%meshes_only .and. sum(self%patches) == 0) call self%unavailable("no visible geometry")
            if (settings%closed .and. self%patches(3) == 0) call self%unavailable("no visible volumes")
            if (self%scene%display%render .and. sum(self%patches(2:)) == 0 .and. .not. settings%meshes_only) then
                call self%unavailable("no visible surfaces or volumes")
            end if
        end associate
        call self%settle()
        call system_clock(after)
        self%open_ms = 1000.0_dp*(after - before)/self%rate
        if (self%options%perspective .and. self%options%stress /= "near") then
            call self%studio%view%set_camera(perspective=.true.)
            call self%check_viewport()
            call self%settle()
        end if
        if (len(self%options%interactions) > 0) then
            allocate (self%scene%display_cache%events)
            call invoke_command(self%scene, select_tool_command)
            call invoke_command(self%scene, clear_selection_command)
            if (self%options%meshes_only) call invoke_command(self%scene, mesh_pick_command)
            if (self%scene%layers(3)) call invoke_command(self%scene, control_net_layer_command)
            if (self%scene%physical_knots) call invoke_command(self%scene, physical_knots_command)
            call self%studio%view%set_layers(controls=.false.)
            call self%check_viewport()
        end if
        ! Only fit after Qt has laid out the panels. Initial widget sizes can
        ! move the model under the sidebar and change the measured pick IDs.
        ! The clipping fixture deliberately places the eye inside the scene.
        if (self%options%stress /= "near") then
            call self%studio%view%fit()
            call self%check_viewport()
        end if
        if (self%options%stress /= "near" .or. len(self%options%interactions) > 0) call self%settle()
        self%width = self%scene%surface%width()
        self%height = self%scene%surface%height()
        call self%studio%view%navigation(self%camera(:2), self%camera(3), self%camera(4:))
    end subroutine open_project

    subroutine check_viewport(self)
        class(studio_session), intent(inout) :: self
        if (self%studio%view%err%has_error()) call self%fail(trim(self%studio%view%err%get_message()))
    end subroutine check_viewport

    subroutine check_document(self)
        class(studio_session), intent(inout) :: self
        if (self%doc%err%has_error()) call self%fail(self%doc%err%get_message())
    end subroutine check_document

    ! One shared finish for every surface and volume in this temporary
    ! workspace. Prepare it before warm-up and keep the source project intact.
    subroutine apply_finish(self)
        use forcad_render, only: texture, texture_mapping, material
        use forcad_studio_materials, only: material_id
        class(studio_session), intent(inout) :: self
        type(texture) :: tile
        type(texture_mapping) :: mapping
        type(material) :: finish_value
        type(target) :: first
        character(:), allocatable :: name
        integer :: i, j, kind, id

        associate (model => self%scene%document%scene)
            ! Template slots and deleted IDs need not belong to this document.
            find_target: do kind = merge(3, 2, self%options%closed), 3
                if (.not. allocated(model%catalog(kind)%entries)) cycle find_target
                do i = 1, size(model%catalog(kind)%entries)
                    call first%patch(kind, i)
                    if (self%doc%exists(first)) exit find_target
                end do
            end do find_target
            if (kind > 3) call self%unavailable("no surface or volume for a material")
            name = "Benchmark"
            i = 0
            do while (material_id(model%library, name) > 0)
                i = i + 1
                name = "Benchmark "//integer_text(i)
            end do
            if (len(self%options%light) > 0) then
                finish_value%roughness = 0.4_dp
                model%light = render_settings()
                if (self%options%light == "point") then
                    model%light%point = .true.
                    model%light%position = model%center + model%radius*[1.0_dp, -1.0_dp, 1.5_dp]
                    model%light%range = 2*model%radius
                end if
            end if
            finish_value%reflection = self%options%reflection*0.01_dp
            finish_value%transmission = self%options%transmission*0.01_dp
            finish_value%boundary = merge(1, 0, self%options%closed)
            finish_value%ray_depth = self%options%ray_depth

            call self%doc%set_material(first, finish_value, name)
            call self%check_document()
            if (self%options%projection >= 0) then
                mapping%projection = self%options%projection
                mapping%patch_local = self%options%patch_local
                where (default_mapping%projection_lengths(self%options%projection)) mapping%scale = model%radius/2
                if (.not. mapping%patch_local) then
                    if (any(mapping%projection == [projection_cylindrical, projection_spherical])) mapping%origin = model%center
                end if
                if (any(default_mapping%projection_lengths(self%options%projection))) then
                    mapping%angle = acos(-1.0_dp)/12
                end if
                if (self%options%projection == projection_uvw) then
                    mapping%repeat = .false.
                    call self%doc%set_texture(name, mapping=mapping, field="mix(u,v,w)")
                else if (self%options%field) then
                    call self%doc%set_texture(name, mapping=mapping, field="mix(u,v,noise(4*u,4*v))")
                else
                    allocate (tile%pixels(512, 512))
                    do j = 1, 512
                        do i = 1, 512
                            tile%pixels(i, j) = merge(int(z'ee9222'), int(z'1662b1'), mod((i - 1)/64 + (j - 1)/64, 2) == 0)
                        end do
                    end do
                    call self%doc%set_texture(name, image=tile, mapping=mapping)
                end if
                call self%check_document()
            end if
            if (self%options%detail) then
                finish_value%channel = [1, 3, 0, 0, 4, 0]
                finish_value%strength(5) = 0.025_dp
                finish_value%anisotropy = 0.55_dp
                finish_value%clearcoat = 0.25_dp
                call self%doc%set_material(first, finish_value, name)
                call self%check_document()
            end if
            ! Bind once across the staged catalog to avoid an undo entry per patch.
            id = material_id(model%library, name)
            if (id <= 0) call self%fail("Benchmark material was not created")
            do kind = 2, 3
                if (.not. allocated(model%catalog(kind)%entries)) cycle
                if (self%options%closed .and. kind == 2) cycle
                associate (entries => model%catalog(kind)%entries)
                    entries%material_id = id
                    do i = 1, size(entries)
                        entries(i)%face_ids = 0
                    end do
                end associate
            end do
        end associate
    end subroutine apply_finish

    subroutine add_environment(self)
        use forcad_render, only: environment
        class(studio_session), intent(inout) :: self
        type(environment) :: env

        env%enabled = .true.
        env%background = .true.
        env%specular = .true.
        env%diffuse = .true.
        if (self%options%sky) then
            env%horizon = [0.6_dp, 0.8_dp, 1.1_dp]
            env%zenith = [0.05_dp, 0.18_dp, 0.6_dp]
            env%ground = [0.04_dp, 0.025_dp, 0.02_dp]
            env%azimuth = acos(-1.0_dp)/12
            env%sun = .true.
            env%direction = [-1, 2, 1]
            env%solar_diameter = acos(-1.0_dp)/18
            env%sun_intensity = 12
            call self%doc%set_environment(env, remove_image=.true.)
        else
            call self%doc%set_environment(env, path=self%options%panorama)
        end if
        call self%check_document()
    end subroutine add_environment

    ! Scale the emitters with the model and hold their total power constant.
    ! Only this temporary document is modified. Installation is outside all timings.
    subroutine add_sources(self)
        use forcad_studio_lights, only: light_id
        use forcad_render, only: emitter => light, light_point, light_disk
        use forcad_studio_units, only: display_length, unit_m
        class(studio_session), intent(inout) :: self
        type(emitter) :: source
        character(:), allocatable :: name
        integer :: i, n
        real(dp) :: angle, radius, metres

        associate (model => self%scene%document%scene)
            n = 0
            radius = max(model%radius, tiny(1.0_dp))
            metres = display_length(radius, self%scene%document%model_unit, unit_m)
            do i = 1, self%options%source_count
                angle = 2*acos(-1.0_dp)*(i - 1)/self%options%source_count
                do
                    n = n + 1
                    name = "Benchmark light "//integer_text(n)
                    if (light_id(model%lights, name) == 0) exit
                end do
                source%kind = light_point
                source%position = model%center + radius*[1.5_dp*cos(angle), 1.5_dp*sin(angle), 1.5_dp]
                source%intensity = 3*metres**2/self%options%source_count
                source%cutoff = 4*radius
                source%shadows = self%options%shadows
                if (self%options%area_samples > 0) then
                    source%kind = light_disk
                    source%width = 0.5_dp*radius
                    source%direction = model%center - source%position
                    source%intensity = source%intensity/(acos(-1.0_dp)*(metres/4)**2)
                    source%samples = self%options%area_samples
                end if
                if (.not. source%is_valid()) call self%fail("Invalid light source for this model scale")
                call self%doc%set_light(name, source)
                call self%check_document()
            end do
        end associate
    end subroutine add_sources

    ! Use the Core and document APIs for scale-independent fixtures.
    subroutine prepare_stress(self)
        use forcad_core, only: frame, surface, volume
        use forcad_render, only: material
        use forcad_studio_mesh_section, only: section_fixed
        class(studio_session), intent(inout) :: self
        type(frame) :: placement
        type(surface) :: panel
        type(volume) :: block
        type(target) :: item, grid
        character(:), allocatable :: name
        integer :: i, n
        real(dp) :: center(3), radius, origin(3), dims(3)

        if (self%options%stress == "flight") return
        if (.not. self%scene%document%scene%framed) then
            call self%unavailable("stress fixtures require visible geometry")
        end if
        center = self%scene%document%scene%center
        radius = self%scene%document%scene%radius
        if (radius <= 0) call self%unavailable("stress fixtures require nonzero project bounds")
        n = 1
        if (self%options%stress == "uneven") n = 145
        if (self%options%stress == "overlap") n = 12
        do i = 1, n
            select case (self%options%stress)
            case ("near")
                origin = [0.05_dp, -1.25_dp, -0.4_dp]
                dims = [0.5_dp, 1.25_dp, 0.8_dp]
            case ("section")
                origin = [-1.0_dp, -1.0_dp, -0.5_dp]
                dims = [2.0_dp, 2.0_dp, 1.0_dp]
            case ("overlap")
                origin = [-1.0_dp, -1.0_dp, 0.1_dp + 0.02_dp*i]
                dims = [2.0_dp, 2.0_dp, 0.0_dp]
            case ("uneven")
                origin = [-1.5_dp, -1.5_dp, -0.7_dp]
                dims = [3.0_dp, 3.0_dp, 0.0_dp]
                if (i > 1) then
                    origin = [(mod(i - 2, 12) - 5.5_dp)*0.20_dp, ((i - 2)/12 - 5.5_dp)*0.20_dp, 0.35_dp]
                    dims = [0.04_dp, 0.04_dp, 0.0_dp]
                end if
            case default
                error stop "Unknown stress case"
            end select
            placement%origin = center + radius*origin
            name = "Benchmark "//self%options%stress//" "//integer_text(i)
            if (dims(3) > 0) then
                call block%box(radius*dims, [2, 2, 2], frame=placement)
                if (.not. block%err%ok) call self%fail(block%err%get_message())
                call self%doc%add(block, item, name)
            else
                call panel%rectangle(radius*dims(:2), [2, 2], frame=placement)
                if (.not. panel%err%ok) call self%fail(panel%err%get_message())
                call self%doc%add(panel, item, name)
            end if
            call self%check_document()
            if (self%options%stress == "overlap") then
                call self%doc%set_material(item, material(opacity=48.0_dp/255))
                call self%check_document()
            end if
        end do
        if (self%options%stress == "section") then
            call self%doc%generate_mesh(item, [32, 32, 31], grid, conforming=.false.)
            call self%check_document()
            self%scene%section%mode = section_fixed
            self%scene%section%exact = .true.
            self%scene%section%distance = center(3)
        end if
        call frame_workspace_scene(self%scene)
        if (self%options%stress == "near") then
            ! Use the original bounds to keep the eye outside the new box,
            ! with one side crossing the near plane for any project aspect.
            call self%studio%view%set_camera(perspective=.true., eye=center - [0.0_dp, 0.6_dp*radius, 0.0_dp], &
                                             target=center, up=[0.0_dp, 0.0_dp, 1.0_dp])
            call self%check_viewport()
        end if
    end subroutine prepare_stress

    subroutine describe_project(self)
        class(studio_session), intent(inout) :: self
        integer :: kind, id

        associate (settings => self%options)
            self%setting_label = ""
            if (settings%results) self%setting_label = " [128 x 64 quads, 4 steps]"
            if (len(settings%stress) > 0) self%setting_label = self%setting_label//" [stress "//settings%stress//"]"
            if (settings%projection >= 0) self%setting_label = self%setting_label//" ["// &
                                                               trim(default_mapping%projection_name(settings%projection))//"]"
            if (settings%area_samples > 0) then
                self%setting_label = self%setting_label//" [+"//integer_text(settings%source_count)//" disks x "// &
                                     integer_text(settings%area_samples)//" samples]"
            else if (settings%source_count > 0) then
                self%setting_label = self%setting_label//" [+"//integer_text(settings%source_count)//" point sources]"
            end if
            if (settings%detail) self%setting_label = self%setting_label//" [detail]"
            if (settings%reflection > 0) self%setting_label = self%setting_label//" [reflection "// &
                                                              integer_text(settings%reflection)//"%]"
            if (settings%transmission > 0) self%setting_label = self%setting_label//" [transmission "// &
                                                                integer_text(settings%transmission)//"%]"
            if (settings%closed) self%setting_label = self%setting_label//" [closed]"
            if (settings%reflection + settings%transmission > 0) self%setting_label = self%setting_label//" [depth "// &
                                                                                      integer_text(settings%ray_depth)//"]"
            if (settings%sky) self%setting_label = self%setting_label//" [sky]"
            if (len(settings%panorama) > 0) self%setting_label = self%setting_label//" [panorama]"
            if (settings%shadows) self%setting_label = self%setting_label//" [shadows]"
            if (settings%perspective) self%setting_label = self%setting_label//" [perspective]"
            if (settings%field) self%setting_label = self%setting_label//" [field]"
            if (settings%patch_local) self%setting_label = self%setting_label//" [patch local]"
            if (len(settings%light) > 0) self%setting_label = self%setting_label//" ["//settings%light//" light]"
            if (self%scene%display%render) self%setting_label = self%setting_label//" [Render]"
            if (self%scene%display%render .and. self%scene%document%scene%light%hdr) then
                self%setting_label = self%setting_label//" [HDR]"
            end if
            self%mesh_visible = has_visible_meshes(self%scene)
            self%patches = 0
            if (settings%meshes_only) then
                self%setting_label = self%setting_label//" [Meshes only]"
                return
            end if
        end associate
        do kind = 1, size(self%patches)
            associate (catalog => self%scene%document%scene%catalog(kind))
                if (.not. allocated(catalog%entries)) cycle
                do id = 1, size(catalog%entries)
                    if (scene_patch_drawn(self%scene, kind, id)) self%patches(kind) = self%patches(kind) + 1
                end do
            end associate
        end do
    end subroutine describe_project

    subroutine open_outputs(self)
        class(studio_session), intent(inout) :: self
        integer :: io

        self%csv_flags = quoted(compiler_flags())
        if (len(self%options%capture) > 0) then
            if (QDir_exists(self%options%capture)) call self%fail("Capture directory already exists")
            if (.not. QDir_mkpath(self%options%capture)) call self%fail("Cannot create capture directory")
        end if
        if (len(self%options%interactions) > 0) then
            open (newunit=self%interaction_unit, file=self%options%interactions, status="new", action="write", iostat=io)
            if (io /= 0) call self%fail("Cannot create interaction timing file")
            write (self%interaction_unit, "(a)") "view,rep,action,feedback_ms,dispatch_ms,max_event_ms,scene_redrawn,"// &
                "rank,id,part,item,peak_bytes,compiler,compiler_options,omp_threads,studio_version,project,project_id,"// &
                "width,height,geometry,arguments,repeats,mode,setting_label,samples_per_pixel,"// &
                "first_paint_ms,paints,scene_paints,discarded_passes,trace_resets,overlay_compositions,"// &
                "coverage_bytes,guide_ms,shade_passes,fallbacks,index_builds,index_refits,coverage_allocations"
            if (.not. self%options%tracing) return
        end if
        if (self%options%tracing) then
            open (newunit=self%unit, file=self%options%csv, status="new", action="write", iostat=io)
            if (io /= 0) call self%fail("Cannot create a new Trace file")
            write (self%unit, &
                   "(a)") "view,repeat,width,height,spp,bounces,seed,omp_threads,setup_ms,total_ms,max_event_ms,"// &
             "primary_samples_per_s,peak_bytes,compiler,compiler_options,studio_version,project,options,frames,sampling_ms,"// &
                "setting_label,project_id,geometry,unresolved,repeats,primitives,index_bytes"
            return
        end if
        if (len(self%options%stages) > 0) then
            open (newunit=self%stage_unit, file=self%options%stages, status="new", action="write", iostat=io)
            if (io /= 0) call self%fail("Cannot create a new stage timing file")
            write (self%stage_unit, &
                   "(a)") "view,action,rep,frame,elapsed_ms,render_ms,mesh_projection_ms,cad_projection_ms,"// &
            "geometry_setup_ms,raster_ms,overlay_ms,other_render_ms,band_init_ms,band_faces_ms,band_lines_ms,band_resolve_ms,"// &
                "grid_coverage_ms,grid_shading_ms"
            allocate (self%scene%frame_stages)
        end if
        if (len(self%options%csv) == 0) return
        open (newunit=self%unit, file=self%options%csv, status="new", action="write", iostat=io)
        if (io /= 0) call self%fail("Cannot create CSV file "//self%options%csv)
        self%csv_prefix = quoted(compiler_version())//","//quoted(self%threads)//","
        self%csv_suffix = ","//self%csv_flags//","//quoted(forcad_version())//","// &
                          quoted(self%project_name)//","// &
                          quoted(benchmark_arguments())//","
        write (self%unit, "(a)") "compiler,omp_num_threads,width,height,view,action,rep,frame,elapsed_ms,render_ms,peak_mib,"// &
            "options,studio_version,project,arguments,visible_curves,visible_surfaces,visible_volumes,"// &
            "mesh_visible,repeats,frames_per_action,samples_per_pixel,start_scale,projected_points,display_quads,"// &
            "spacing_px,tolerance_px,adaptive,target_fps,frame_samples_per_pixel,pixel_step,setting_label,project_id,"// &
            "geometry,open_ms,settle_ms,pick_us,refinement_mib,refinement_point_limit,grid_bytes,max_settle_event_ms,"// &
            "environment_id"
    end subroutine open_outputs

    ! Time operator input through Qt event delivery and the settled canvas.
    ! Do not call view%draw here. It explicitly requests a new scene frame.
    subroutine interact(self, view, rep)
        class(studio_session), intent(inout) :: self
        character(*), intent(in) :: view
        integer, intent(in) :: rep
        type(target) :: hit, other, primary
        character(7) :: mode
        type(QTreeWidgetItem) :: row
        type(selection) :: selected, current
        integer :: i, j
        real(dp) :: x, y

        mode = "idle"
        if (self%options%results) then
            mode = "results"
            hit = self%results%grid
            call self%results%connect(self%studio, self%doc)
            if (self%studio%err%has_error()) call self%fail(self%studio%err%get_message())
            call self%settle()
            call action("visit-geometry")
            call action("visit-mesh")
            call action("publish")
            call action("accept")
            call action("display")
            call action("step")
            call action("interpolate")
            call action("invalidate")
            call self%studio%disconnect_simulation()
            if (self%studio%err%has_error()) call self%fail(self%studio%err%get_message())
            call self%settle()
            call action("remesh")
            flush (self%interaction_unit)
            return
        end if

        if (self%options%tracing) then
            ! A lightweight overlay while the sampler owns the output.
            mode = "trace"
            call action("points-on")
            call action("points-off")
            flush (self%interaction_unit)
            return
        end if

        ! Exercise the same fallback as a failed cache reservation, without
        ! changing the sample count, camera, geometry or lighting.
        if (self%options%rebuild_coverage) then
            associate (cache => self%scene%display_cache)
                if (allocated(cache%visible%depth)) deallocate (cache%visible%depth)
                cache%events%coverage_bytes = 0
            end associate
        end if
        ! Find a real visible feature before timing any action. Avoid panels.
        search: do j = 1, rows
            y = real(self%height, dp)*j/(rows + 1)
            do i = 1, columns
                x = real(self%width, dp)*i/(columns + 1)
                if (.not. workspace_view_hit(self%scene, x, y)) cycle
                if (self%options%meshes_only) then
                    hit = self%studio%view%pick_cell(x, y)
                else
                    hit = self%studio%view%pick(x, y)
                end if
                if (hit%id > 0) exit search
            end do
        end do search
        if (hit%id <= 0) call self%unavailable("no visible target on the interaction probe grid")
        primary = hit
        if (.not. self%options%meshes_only) call primary%patch(hit%rank, hit%id)
        call selected%add(primary)
        call action("query")
        call action("hover")
        call action("click")
        if (.not. self%options%meshes_only) then
            call action("points-on")
            call action("points-off")
            call action("net-on", control_net_layer_command)
            call action("net-off", control_net_layer_command)
            call action("knots-on", physical_knots_command)
            call action("knots-off", physical_knots_command)
        end if
        call action("grid-toggle", world_grid_command)
        call action("grid-restore", world_grid_command)
        call action("clear", clear_selection_command)
        call action("select")
        if (.not. self%options%meshes_only) then
            ! Select another visible object through the actual Scene widget,
            ! then add the pointer target through the public selection API.
            tree: do i = 1, size(self%patches)
                if (self%patches(i) == 0) cycle tree
                do j = 1, self%scene%document%patches%patch_count(i)
                    if (i == hit%rank .and. j == hit%id) cycle
                    if (.not. scene_patch_drawn(self%scene, i, j)) cycle
                    call other%patch(i, j)
                    row = project_target_row(self%scene%widgets%project_browser, other)
                    if (row%isNull()) cycle
                    call action("tree")
                    call selected%add(other)
                    call action("multi")
                    exit tree
                end do
            end do tree
        end if
        call action("leave")
        call action("reset", clear_selection_command)
        flush (self%interaction_unit)

    contains

        subroutine action(name, command)
            character(*), intent(in) :: name
            integer, optional, intent(in) :: command
            integer(int64) :: before, start, dispatched, now, prior, longest, origin, samples
            logical :: pending
            type(target) :: subject, probe
            type(viewport_events) :: initial, final
            real(dp) :: first_paint_ms
            origin = 0
            samples = 0
            if (self%options%tracing) then
                associate (job => self%scene%display_cache%lights%output)
                    origin = job%origin
                    samples = job%image%samples_taken
                end associate
            end if
            before = self%scene%last_frame
            initial = self%scene%display_cache%events
            first_paint_ms = -1.0_dp
            call system_clock(start)
            select case (name)
            case ("query")
                if (self%options%meshes_only) then
                    probe = self%studio%view%pick_cell(x, y)
                else
                    probe = self%studio%view%pick(x, y)
                end if
            case ("hover")
                call self%mouse(QEvent_MouseMove, x, y, Qt_NoButton, Qt_NoButton)
            case ("leave")
                ! A point at the canvas edge may still hit clipped geometry.
                block
                    use qt, only: QEvent, QEvent_Leave
                    type(QEvent) :: event
                    logical :: delivered

                    event = QEvent(QEvent_Leave)
                    delivered = QCoreApplication_sendEvent(self%scene%surface, event)
                    call event%delete()
                    if (.not. delivered) call self%fail("Viewport did not accept a leave event")
                end block
            case ("click")
                call self%mouse(QEvent_MouseButtonPress, x, y, Qt_LeftButton, Qt_LeftButton)
                call self%mouse(QEvent_MouseButtonRelease, x, y, Qt_LeftButton, Qt_NoButton)
            case ("points-on", "points-off")
                call self%studio%view%set_layers(controls=name == "points-on")
                call self%check_viewport()
            case ("tree")
                call self%scene%widgets%project_browser%tree%setCurrentItem(row)
            case ("select", "multi")
                call self%studio%view%select(selected)
                call self%check_viewport()
            case default
                if (present(command)) then
                    call invoke_command(self%scene, command)
                else
                    call self%results%execute(name, self%studio, self%doc)
                end if
            end select
            call system_clock(dispatched)
            if (self%options%results) then
                if (self%studio%err%has_error()) call self%fail(self%studio%err%get_message())
                call self%check_document()
                call self%check_viewport()
            end if
            longest = dispatched - start
            if (self%scene%display_cache%events%painted > initial%painted) then
                first_paint_ms = 1000.0_dp*longest/self%rate
            end if
            do
                call system_clock(prior)
                call QApplication_processEvents()
                call system_clock(now)
                longest = max(longest, now - prior)
                if (first_paint_ms < 0 .and. self%scene%display_cache%events%painted > initial%painted) then
                    first_paint_ms = 1000.0_dp*(now - start)/self%rate
                end if
                if (now - start > 300*self%rate) call self%fail("Interaction timed out during "//name)
                pending = self%scene%viewport_hover_timer%isActive()
                if (name == "publish") then
                    if (self%studio%simulation_status() /= "Current") pending = .true.
                    if (self%studio%err%has_error()) call self%fail(self%studio%err%get_message())
                end if
                if (.not. pending .and. self%studio%view%settled()) exit
                call QThread_msleep(1)
            end do
            ! Queued updates from a timer callback can be delivered one turn later.
            call system_clock(prior)
            call QApplication_processEvents()
            call system_clock(now)
            longest = max(longest, now - prior)
            final = self%scene%display_cache%events
            if (first_paint_ms < 0 .and. final%painted > initial%painted) first_paint_ms = 1000.0_dp*(now - start)/self%rate
            if (self%options%tracing) then
                if (.not. self%studio%view%render_active()) call self%fail("Interaction stopped Trace")
                associate (job => self%scene%display_cache%lights%output)
                    if (job%origin /= origin .or. job%image%samples_taken < samples) call self%fail("Interaction reset Trace")
                end associate
            else
                select case (name)
                case ("query")
                    if (probe%id /= hit%id .or. probe%rank /= hit%rank .or. probe%part /= hit%part .or. &
                        probe%item /= hit%item .or. probe%feature /= hit%feature) then
                        call self%fail("Picking changed between probes")
                    end if
                case ("tree")
                    current = self%studio%view%selection()
                    if (.not. current%contains(other)) call self%fail("Tree did not select the requested patch")
                case ("click", "select", "multi")
                    current = self%studio%view%selection()
                    if (.not. current%matches(selected)) call self%fail("Viewport selection did not match the request")
                case ("clear", "reset")
                    current = self%studio%view%selection()
                    if (current%count() /= 0) call self%fail("Viewport selection was not cleared")
                case default
                    continue
                end select
                if (rep == 0 .and. len(self%options%capture) > 0) then
                    call self%studio%view%capture(self%options%capture//"/"//view//"-"//name//".png")
                    call self%check_viewport()
                end if
            end if
            if (self%options%results) call self%results%verify(name, self%studio, self%doc)
            subject = hit
            if (name == "visit-geometry") subject = self%results%patch
            if (name == "tree") subject = other
            write (self%interaction_unit, '(*(g0,:,","))') view, rep, name, 1000.0_dp*(now - start)/self%rate, &
                1000.0_dp*(dispatched - start)/self%rate, 1000.0_dp*longest/self%rate, &
                merge(1, 0, self%scene%last_frame /= before), subject%rank, subject%id, subject%part, subject%item, &
                benchmark_peak_bytes(), quoted(compiler_version()), self%csv_flags, quoted(self%threads), &
                quoted(forcad_version()), quoted(self%project_name), self%project_id, self%width, self%height, &
                self%options%geometry, quoted(benchmark_arguments()), self%options%repeats, &
                trim(mode), quoted(self%setting_label), self%still_samples, &
                first_paint_ms, final%painted - initial%painted, final%scenes - initial%scenes, &
                final%discarded - initial%discarded, final%resets - initial%resets, final%overlays - initial%overlays, &
                final%coverage_bytes, 1000.0_dp*(final%guide_ticks - initial%guide_ticks)/self%rate, &
                final%shading - initial%shading, final%fallback - initial%fallback, final%builds - initial%builds, &
                final%refits - initial%refits, final%allocations - initial%allocations
        end subroutine action
    end subroutine interact

    ! Run the same queued Qt job as the Trace button. Measure presentation and
    ! event handling here, keeping the headless sampling benchmark independent.
    subroutine trace_still(self, view, rep)
        use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
        use forcad_render, only: camera, frame_plan
        class(studio_session), intent(inout) :: self
        character(*), intent(in) :: view
        integer, intent(in) :: rep
        integer(int64) :: begun, previous, now, last_progress, delay, max_delay, completed, last_count
        real(dp) :: elapsed_ms, setup_ms
        real(dp), parameter :: ms = 1000.0_dp
        type(camera) :: lens
        type(frame_plan) :: motion
        logical :: probe

        associate (settings => self%options)
            probe = len(settings%interactions) > 0
            motion = settings%motion
            if (motion%frames > 1) then
                ! The benchmark orbits the fitted camera target on every project.
                lens = self%studio%view%camera()
                motion%axis = -lens%basis(2, :)
                motion%pivot = lens%center
            end if
            call system_clock(begun)
            if (motion%frames > 1) then
                call self%studio%view%start_render(settings%trace_settings, motion, settings%capture, &
                                                   settings%reconstruction)
            else
                call self%studio%view%start_render(settings%trace_settings, filter=settings%reconstruction)
            end if
            call self%check_viewport()
            last_progress = begun
            last_count = 0
            max_delay = 0
            do
                call system_clock(previous)
                call QApplication_processEvents()
                call system_clock(now)
                delay = now - previous
                max_delay = max(max_delay, delay)
                if (.not. self%studio%view%render_active()) then
                    call self%fail("Studio stopped Trace before the image was complete")
                end if
                associate (image => self%scene%display_cache%lights%output%image)
                    completed = int(self%width, int64)*self%height*settings%trace_settings%samples* &
                                self%scene%display_cache%lights%output%frame + image%samples_taken
                    if (image%finished) exit
                    if (completed /= last_count) last_progress = now
                    last_count = completed
                end associate
                if (probe .and. completed > 0) then
                    call self%interact(view, rep)
                    probe = .false.
                end if
                if (now - last_progress > 300*self%rate) call self%fail("No progress in Studio Trace for five minutes")
                call QThread_msleep(1)
            end do
            associate (job => self%scene%display_cache%lights%output)
                if (probe) call self%fail("Trace ended before an interaction. Increase --spp.")
                if (job%image%unresolved /= 0) call self%unavailable("unresolved CAD ray intersections")
                if (job%image%unsupported) call self%unavailable("ambiguous material boundaries")
                if (job%image%passes /= settings%trace_settings%samples .or. .not. all(ieee_is_finite(job%image%rgb))) then
                    call self%fail("Invalid Studio Trace output")
                end if
                setup_ms = ms*(job%origin - begun)/self%rate
            end associate
            if (.not. allocated(self%scene%display_cache%lights%shadows)) call self%fail("Missing Trace geometry")
            associate (index => self%scene%display_cache%lights%shadows%index)
                if ((settings%geometry == "nurbs") .neqv. (index%direct_count() > 0)) then
                    call self%fail("Requested geometry was not used for Trace")
                end if
            end associate
            elapsed_ms = ms*(now - begun)/self%rate
            if (rep == 0) then
                if (len(settings%capture) > 0) then
                    call self%studio%view%capture(settings%capture//"/"//view//".hdr", linear=.true.)
                    call self%check_viewport()
                end if
            else
                write (self%unit, '(*(g0,:,","))') view, rep, self%width, self%height, settings%trace_settings%samples, &
                    settings%trace_settings%bounces, &
                    settings%trace_settings%seed, quoted(self%threads), setup_ms, elapsed_ms, ms*max_delay/self%rate, &
                    ms*completed/elapsed_ms, &
                    benchmark_peak_bytes(), quoted(compiler_version()), self%csv_flags, &
                    quoted(forcad_version()), &
                    quoted(self%project_name), quoted(benchmark_arguments()), settings%motion%frames, &
                    ms*self%scene%display_cache%lights%output%work_ticks/self%rate, &
                    quoted(self%setting_label), self%project_id, settings%geometry, &
                    self%scene%display_cache%lights%output%image%unresolved, settings%repeats, &
                    self%scene%display_cache%lights%shadows%index%count(), self%scene%display_cache%lights%shadows%index%bytes()
                flush (self%unit)
                print "(a,i0,a,f0.1,a)", view//" still ", rep, " completed in ", elapsed_ms, " ms"
            end if
        end associate
        call self%studio%view%stop_render()
    end subroutine trace_still

    subroutine settle(self)
        class(studio_session), intent(inout) :: self
        integer(int64) :: start, now, dispatch, longest

        longest = 0
        call self%studio%view%draw()
        call self%check_viewport()
        call system_clock(start)
        do
            call system_clock(dispatch)
            call QApplication_processEvents()
            call system_clock(now)
            longest = max(longest, now - dispatch)
            if (now - start > 300*self%rate) call self%fail("Timed out waiting for viewport refinement")
            if (.not. viewport_navigation_active(self%scene)) then
                if (self%studio%view%settled()) exit
            end if
            call QThread_msleep(1)
        end do
        self%max_settle_event_ms = 1000.0_dp*longest/self%rate
        if (self%studio%view%samples() /= self%still_samples) then
            call self%fail("Viewport did not restore full detail")
        end if
        if (self%options%sky .or. len(self%options%panorama) > 0) then
            if (.not. allocated(self%scene%display_cache%lights)) call self%fail("No environment lighting")
            associate (cache => self%scene%display_cache%lights)
                if (cache%sky_failed .or. .not. allocated(cache%illumination%sky)) then
                    call self%fail("Environment preparation failed")
                end if
                if (len(self%options%panorama) > 0 .and. cache%illumination%sky%generation /= 1) then
                    call self%fail("Panorama filter was rebuilt")
                end if
            end associate
        end if
        if (self%options%geometry == "nurbs" .and. .not. self%options%meshes_only) then
            if (sum(self%patches(2:)) == 0) call self%unavailable("no CAD faces to query")
            if (.not. allocated(self%scene%display_cache%lights)) call self%fail("No CAD cache")
            associate (cache => self%scene%display_cache%lights)
                if (allocated(cache%visibility_warning)) call self%fail(cache%visibility_warning)
                if (.not. allocated(cache%shadows)) call self%fail("No direct visibility cache")
                if (cache%shadows%index%direct_count() == 0) call self%unavailable("no active NURBS boundaries")
            end associate
        end if
        if (self%options%shadows .or. self%options%reflection + self%options%transmission > 0) then
            if (.not. allocated(self%scene%display_cache%lights)) call self%fail("No prepared lighting")
            associate (cache => self%scene%display_cache%lights)
                if (allocated(cache%visibility_warning)) call self%fail(cache%visibility_warning)
                if (cache%unsupported_boundary) call self%unavailable("ambiguous volume boundary")
                if (.not. allocated(cache%shadows)) call self%fail("No visibility cache")
                if (cache%shadows%index%count() == 0) call self%unavailable("no visible primitives to trace")
            end associate
        end if
    end subroutine settle

    subroutine mouse(self, kind, x, y, button, buttons)
        class(studio_session), intent(inout) :: self
        integer, intent(in) :: kind, button, buttons
        real(dp), intent(in) :: x, y
        type(QMouseEvent) :: event
        logical :: delivered

        event = QMouseEvent(kind, x, y, button, buttons=buttons)
        delivered = QCoreApplication_sendEvent(self%scene%surface, event)
        call event%delete()
        if (.not. delivered) call self%fail("Viewport did not accept a mouse event")
    end subroutine mouse

    subroutine measure_frame(self, action, i, x, y, ms)
        class(studio_session), intent(inout) :: self
        integer, intent(in) :: action, i
        real(dp), intent(inout) :: x, y
        real(dp), intent(out) :: ms
        type(QWheelEvent) :: wheel
        integer(int64) :: before, start, now
        real(dp) :: yaw, zoom
        logical :: delivered

        before = self%scene%last_frame
        yaw = self%scene%yaw
        zoom = self%scene%zoom
        call system_clock(start)
        if (action == 1) then
            if (self%options%stress == "flight") then
                x = x + 0.022_dp*self%width
                y = self%height*(0.6_dp + 0.085_dp*sin(acos(-1.0_dp)*i/frames))
            else
                x = x + 6.0_dp
                y = y + 2.0_dp
            end if
            call self%mouse(QEvent_MouseMove, x, y, Qt_NoButton, Qt_RightButton)
            if (self%scene%yaw == yaw) call self%fail("Orbit did not move the camera")
        else
            if (self%options%stress == "flight") then
                wheel = QWheelEvent(x, y, 0, 60)
            else
                wheel = QWheelEvent(x, y, 0, merge(30, -30, mod(i, 2) == 1))
            end if
            delivered = QCoreApplication_sendEvent(self%scene%surface, wheel)
            call wheel%delete()
            if (.not. delivered .or. self%scene%zoom == zoom) call self%fail("Wheel did not zoom the camera")
        end if
        do
            call QApplication_processEvents()
            call system_clock(now)
            if (self%scene%last_frame /= before) exit
            if (now - start > 30*self%rate) call self%fail("Navigation did not paint a new frame")
            call QThread_msleep(1)
        end do
        ms = 1000.0_dp*real(now - start, dp)/self%rate
        if (.not. self%options%quality%auto_fps .and. (self%scene%viewport_frame_is_preview .or. &
                                                       self%scene%frame_workload%samples /= self%still_samples .or. &
                                                       self%scene%frame_workload%pixel_step /= 1)) then
            call self%fail("Viewport quality changed")
        end if
    end subroutine measure_frame

    subroutine save_frame(self, view, action, i)
        class(studio_session), intent(inout) :: self
        character(*), intent(in) :: view, action
        integer, intent(in) :: i
        character(8) :: number

        write (number, "(i0)") i
        call self%studio%view%capture(self%options%capture//"/"//view//"-"//action//"-"//trim(number)//".png")
        call self%check_viewport()
    end subroutine save_frame

    subroutine record(self, view, action, rep, i, ms)
        class(studio_session), intent(inout) :: self
        character(*), intent(in) :: view, action
        integer, intent(in) :: rep, i
        real(dp), intent(in) :: ms

        associate (sampling => self%options%quality)
            write (self%unit, '(a,2(i0,","),a,2(i0,","),2(f0.6,","),f0.3,a,7(i0,","),f0.6,2(",",i0),17(",",g0))') &
                self%csv_prefix, self%width, self%height, view//","//action//",", &
                rep, i, ms, self%scene%canvas_gesture%frame_time_ms, real(benchmark_peak_bytes(), dp)/1048576, &
                self%csv_suffix, &
                self%patches, merge(1, 0, self%mesh_visible), self%options%repeats, frames, self%still_samples, &
                self%start_scale, &
                self%scene%frame_workload%projected_points, self%scene%frame_workload%display_quads, &
                sampling%spacing, sampling%tolerance, merge(1, 0, sampling%adaptive), merge(sampling%target_fps, &
                                                                                            0.0_dp, sampling%auto_fps), &
                self%scene%frame_workload%samples, self%scene%frame_workload%pixel_step, &
                quoted(self%setting_label), self%project_id, self%options%geometry, self%open_ms, self%settle_ms, self%pick_us, &
                sampling%refinement_mib, self%scene%display_cache%view%point_limit, self%scene%display_cache%grid_bytes, &
                self%max_settle_event_ms, trim(self%environment_id)
        end associate
    end subroutine record

    subroutine record_stages(self, view, action, rep, i, ms)
        class(studio_session), intent(inout) :: self
        character(*), intent(in) :: view, action
        integer, intent(in) :: rep, i
        real(dp), intent(in) :: ms
        real(dp) :: wall(5), frame_ms

        frame_ms = self%scene%canvas_gesture%frame_time_ms
        associate (t => self%scene%frame_stages)
            wall = real([t%mesh, t%patches, t%geometry, t%raster, t%overlay], dp)*(1000.0_dp/self%rate)
            write (self%stage_unit, '(a,",",a,2(",",i0),14(",",f0.6))') view, action, rep, i, ms, frame_ms, wall, &
                frame_ms - sum(wall), &
                real(t%bands, dp)*(1000.0_dp/self%rate)
        end associate
    end subroutine record_stages

    subroutine finish(self)
        class(studio_session), intent(inout) :: self
        if (self%studio%ready()) then
            if (self%studio%view%render_active()) call self%studio%view%stop_render()
            ! Only the private copy is discarded. Never show a save prompt offscreen.
            if (self%studio%project_count() > 0) call self%scene%document%mark_saved()
            nullify (self%doc, self%scene)
            call self%studio%close()
        end if
        call self%directory%delete()
    end subroutine finish

    subroutine unavailable(self, message)
        class(studio_session), intent(inout) :: self
        character(*), intent(in) :: message

        write (error_unit, "(a)") "benchmark-studio: skip "//message
        call self%finish()
        stop 2, quiet = .true.
    end subroutine unavailable

    subroutine fail(self, message)
        class(studio_session), intent(inout) :: self
        character(*), intent(in) :: message

        write (error_unit, "(a)") "benchmark-studio: "//message
        call self%finish()
        stop 1, quiet = .true.
    end subroutine fail

end module benchmark_studio_session
