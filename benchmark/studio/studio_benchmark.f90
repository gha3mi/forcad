program studio_benchmark
    use, intrinsic :: iso_fortran_env, only: compiler_version,compiler_options,error_unit,int64,output_unit
    use, intrinsic :: iso_c_binding, only: c_int,c_int64_t
    use qt, only: QApplication,QApplication_processEvents,QCoreApplication_sendEvent,QThread_msleep, &
        QTemporaryDir,QDir_exists,QDir_mkpath,QMouseEvent,QWheelEvent,QEvent_MouseButtonPress, &
        QEvent_MouseMove,QEvent_MouseButtonRelease,Qt_RightButton,Qt_NoButton
    use forcad_raster, only: projection_code,projection_name,projection_lengths,projection_cylindrical,projection_spherical, &
        projection_uv,projection_uvw,raster_light
    use forcad_texture, only: max_ray_depth
    use forcad_lights, only: max_area_samples
    use studio_benchmark_suite, only: run_suite,default_suite_threads
    use studio_state, only: studio_t,dp,initialize_state,scene_patch_drawn
    use studio_presentation_text, only: studio_version,integer_text,number_text
    use studio_ui, only: build_ui,load_project_workspace,has_visible_meshes
    use studio_commands, only: viewport_shaded
    use studio_command_registry, only: lowercase
    use studio_display_sampling_policy, only: quality_settings_t
    use studio_viewport_camera, only: viewport_sample_count,viewport_raster_step,zoom_live_viewport, &
        sync_viewport_orientation,set_viewport_lens
    use studio_viewport_scene, only: pick_scene_patch
    use studio_viewport_mesh, only: pick_mesh_cell
    use studio_display_refinement, only: display_refinement_pending,finish_display_refinement
    use studio_platform_files, only: current_directory,open_regular,copy_open_file,close_file,resolved_file_path,last_path_separator
    use studio_assistant_system, only: set_process_environment
    use studio_assistant, only: finish_studio_assistant
    use studio_history_storage, only: finish_history_storage
    implicit none(type,external)

    interface
        integer(c_int64_t) function benchmark_peak_bytes() bind(C)
            import c_int64_t
            implicit none(type,external)
        end function benchmark_peak_bytes
    end interface

    integer,parameter :: frames=9,columns=9,rows=6
    integer,parameter :: single_repeats=3,suite_repeats=5,default_ray_depth=2
    character(*),parameter :: output_folder='build/benchmark'
    type(studio_t),target :: scene
    type(quality_settings_t) :: quality
    integer :: still_samples
    type(QApplication) :: app
    type(QTemporaryDir) :: directory
    character(:),allocatable :: project,project_name,filter,csv,capture,error,csv_prefix,csv_suffix,stages
    character(80) :: threads
    real(dp) :: camera(5),start_scale
    integer :: repeats,unit,width,height,status,patches(3),projection,stage_unit,source_count,area_samples
    integer(int64) :: rate,peak
    logical :: started,shadows,mesh_visible,field,patch_local,hdr,perspective
    logical :: sky,detail,closed,render,meshes,meshes_only
    integer :: reflection,transmission,ray_depth
    character(:),allocatable :: light,panorama,suite,counts,snapshot
    logical :: listing

    started=.false.
    call options()
    call system_clock(count_rate=rate)
    if(rate<=0)error stop 'A wall clock is required'
    call get_environment_variable('OMP_NUM_THREADS',threads,status=status)
    if(status/=0)threads='runtime-default'
    directory=QTemporaryDir()
    if(.not.directory%isValid())error stop 'Cannot create benchmark workspace'
    snapshot=''
    if(.not.listing)then
        snapshot=directory%path()//'/'//project(last_path_separator(project)+1:)
        call stage_project()
        call prepare_outputs()
    end if
    if(set_process_environment('FORCAD_STUDIO_CONFIG_DIR',directory%path()//'/config')/=0)call fail('Cannot isolate Studio settings')
    if(set_process_environment('QT_QPA_PLATFORM','offscreen')/=0)call fail('Cannot use the offscreen Qt platform')
    if(set_process_environment('QT_SCALE_FACTOR','1')/=0)call fail('Cannot set Qt display scale')

    if(len(suite)>0)then
        app=QApplication()
        call run_suite(suite,listing,snapshot,directory%path(),filter,repeats,threads,counts,panorama,csv,stages, &
            quoted(measurement_arguments()),error)
        call app%delete()
        if(len(error)>0)call fail(error)
        call directory%delete()
        stop 0,quiet=.true.
    end if

    call initialize_state(scene)
    app=QApplication()
    call build_ui(scene,empty_document=.true.)
    started=.true.
    call scene%window%resize(1536,900)
    call scene%window%show()
    call load_project_workspace(scene,snapshot,error,project_directory=directory%path())
    if(len(error)>0)call fail(error)
    if(projection>=0.or.len(light)>0.or.reflection+transmission>0)call apply_finish()
    if(hdr)scene%document%scene%light%hdr=.true.
    if(sky.or.len(panorama)>0)call add_environment()
    if(source_count>0)call add_sources()
    scene%display%geometry=.not.meshes_only
    scene%display%meshes=meshes
    if(meshes)then
        if(.not.has_visible_meshes(scene))call unavailable('no visible meshes')
    end if
    scene%display%render=render.or.hdr.or.sky.or.len(panorama)>0.or.projection>=0.or.len(light)>0.or. &
        source_count>0.or.reflection+transmission>0
    scene%viewport_quality=quality
    still_samples=viewport_sample_count(scene)
    scene%viewport_style=viewport_shaded
    scene%geometry_edges=.true.
    call describe_project()
    if(.not.meshes_only.and.sum(patches)==0)call unavailable('no visible geometry')
    if(closed.and.patches(3)==0)call unavailable('no visible volumes')
    if(scene%display%render.and.sum(patches(2:))==0.and..not.meshes_only)call unavailable('no visible surfaces or volumes')
    call settle()
    if(perspective)then
        call set_viewport_lens(scene,error,perspective=.true.)
        if(len(error)>0)call fail(error)
        call settle()
    end if
    width=scene%surface%width()
    height=scene%surface%height()
    camera=[scene%yaw,scene%pitch,scene%zoom,scene%pan_x,scene%pan_y]
    call open_outputs()
    print '(a)',compiler_version(),'OMP_NUM_THREADS='//trim(threads)
    print '(a)', 'Spacing '//number_text(quality%spacing)//' px, tolerance '//number_text(quality%tolerance)// &
        ' px, samples/pixel '//integer_text(still_samples)//', adaptive '//trim(merge('on ','off',quality%adaptive))
    if(quality%auto_fps)print '(a)','Auto FPS target '//number_text(quality%target_fps)
    print '(a,i0,a,i0,a,i0,a,i0)', 'Viewport ',width,' x ',height,'   Visible patches ',sum(patches),'   Repeats ',repeats
    print '(2a,3(a,i0))','Project ',project_name,'   Curves ',patches(1),'   Surfaces ',patches(2),'   Volumes ',patches(3)
    print '(a)', 'View     Action     Frames   Median ms      P95 ms          FPS'
    flush(output_unit)
    if(filter/='close')call run_view('fit')
    if(filter/='fit')call run_view('close')
    if(len(csv)>0)then
        close(unit)
        print '(a)','Results saved to '//csv
    end if
    if(len(stages)>0)close(stage_unit)
    peak=benchmark_peak_bytes()
    if(peak>=0)print '(a,f0.1,a)','Peak resident memory ',real(peak,dp)/1048576,' MiB'
    call finish()

contains

    subroutine show_help()
        use forcad_raster, only: raster_sample_counts
        type(quality_settings_t) :: defaults
        character(:),allocatable :: samples
        integer :: i

        samples=integer_text(raster_sample_counts(1))
        do i=2,size(raster_sample_counts)
            samples=samples//', '//integer_text(raster_sample_counts(i))
        end do
        print '(a)', &
            'ForCAD Studio | Viewport benchmark', &
            'Measure orbit and zoom on a temporary copy of a project.', &
            '', &
            'Usage', &
            '  studio_benchmark --project FILE [--suite LIST] [OPTIONS]', &
            '  studio_benchmark --list [--suite LIST] [--threads LIST]', &
            '', &
            'Run settings', &
            '  --project FILE       Input .fcad file, required for every run.', &
            '  --case VIEW          fit (opening view), close (zoomed) or all (default).', &
            '  --repeat N           Passes after warm-up ('//integer_text(single_repeats)// &
                ' for one run, '//integer_text(suite_repeats)//' per suite case).', &
            '  --environment FILE   Use a Radiance .hdr panorama in a single run or', &
            '                       include the panorama case in lighting tests.', &
            '  --list               List configuration IDs without opening a project.', &
            '  -h, --help           Show this help and exit.', &
            '', &
            'Suites', &
            '  --suite LIST         Run all or a comma-separated mix of groups and IDs.', &
            '                       Choose from display, quality, aa, spacing, tolerance,', &
            '                       texture, lighting, rays, depth, scaling.', &
            '  --threads LIST       Extra thread counts for scaling, e.g. 1,2,4.', &
            '                       Defaults to powers of two below the reference count.', &
            '  OMP_NUM_THREADS      Reference thread count (default '//integer_text(default_suite_threads)// &
                ' for suites).', &
            '', &
            'Output', &
            '  --csv FILE           Frame timings (default '//output_folder//'/<compiler>.csv).', &
            '  --stages FILE        Stage timings. Suites profile each case separately.', &
            '                       For a single run, add --csv to save both files.', &
            '  Use new filenames. Existing CSVs are never overwritten.', &
            '', &
            'Single run (omit --suite for the options below)', &
            '  Geometry uses basic shading by default. Texture, lighting and ray', &
            '  effects enable rendering automatically.', &
            '  --render             Use project materials and lighting.', &
            '  --meshes             Overlay visible meshes on geometry.', &
            '  --meshes-only        Show only visible meshes.', &
            '  --perspective        Use a perspective camera.', &
            '  --capture DIR        Save warm-up PNGs and pick IDs in a new directory.', &
            '', &
            'Sampling', &
            '  --spacing PX         Target point spacing (default '//number_text(defaults%spacing)//' px).', &
            '  --tolerance PX       Curvature tolerance (default '//number_text(defaults%tolerance)//' px).', &
            '  --aa N               Choose '//samples//' samples per pixel.', &
            '                       Defaults to '//integer_text(defaults%samples)//' for geometry and '// &
                integer_text(defaults%render_samples)//' for rendering.', &
            '  --no-adaptive        Disable curvature-based refinement.', &
            '  --auto-fps FPS       Adjust detail during navigation to target this rate.', &
            '', &
            'Textures', &
            '  --texture MODE       uv, planar, cylindrical, spherical, box, triplanar', &
            '                       or uvw (volume field).', &
            '  --patch-local        Anchor spatial mapping to each patch (excludes uv, uvw).', &
            '  --field              Generate a procedural texture (uv by default).', &
            '  --detail             Add surface detail, anisotropy and clearcoat.', &
            '', &
            'Lighting and shadows', &
            '  --light TYPE         Set the benchmark light to camera or point.', &
            '  --lights N           Add N point lights with fixed total intensity.', &
            '  --hdr                Resolve shading in linear light.', &
            '  --sky                Use a procedural sky. Incompatible with --environment.', &
            '  --shadows            Enable cast shadows. Adds one light if needed.', &
            '  --area-samples N     Enable disk shadows with 1 to '//integer_text(max_area_samples)//' samples.', &
            '', &
            'Ray tracing', &
            '  --reflection PCT     Reflection strength (1 to 100 percent).', &
            '  --transmission PCT   Transmission strength (1 to 100 percent).', &
            '  --closed             Apply --transmission to closed volumes only.', &
            '  --ray-depth N        Maximum ray depth (1 to '//integer_text(max_ray_depth)// &
                ', default '//integer_text(default_ray_depth)//').', &
            '', &
            'Examples', &
            '  studio_benchmark --list --suite display,scaling', &
            '  studio_benchmark --project examples/studio/chess.fcad --suite all', &
            '  studio_benchmark --project model.fcad --suite display,reflection-3', &
            '  studio_benchmark --project model.fcad --case close --render --aa 4'
    end subroutine show_help

    subroutine options()
        integer :: i,io,n
        character(:),allocatable :: key,value

        logical :: specific,explicit_repeat

        specific=.false.
        explicit_repeat=.false.
        suite=''
        counts=''
        listing=.false.
        project=''
        filter='all'
        projection=-1
        field=.false.
        hdr=.false.
        perspective=.false.
        patch_local=.false.
        light=''
        repeats=single_repeats
        source_count=0
        sky=.false.
        detail=.false.
        reflection=0
        transmission=0
        ray_depth=default_ray_depth
        closed=.false.
        panorama=''
        shadows=.false.
        area_samples=0
        csv=''
        stages=''
        render=.false.
        meshes=.false.
        meshes_only=.false.
        capture=''
        i=1
        do while(i<=command_argument_count())
            key=argument(i)
            select case(key)
            case('-h','--help')
                call show_help()
                stop
            case('--list')
                listing=.true.
                i=i+1
                cycle
            case('--suite','--threads','--project','--case','--repeat','--environment','--csv','--stages')
                ! Common selection and output options.
            case default
                specific=.true.
            end select
            if(key=='--render'.or.key=='--meshes'.or.key=='--meshes-only')then
                if(key=='--render')then
                    render=.true.
                else
                    if(meshes.and.(meshes_only.neqv.(key=='--meshes-only')))call fail('Choose --meshes or --meshes-only')
                    meshes=.true.
                    meshes_only=key=='--meshes-only'
                end if
                i=i+1
                cycle
            end if

            if(key=='--no-adaptive')then
                quality%adaptive=.false.
                i=i+1
                cycle
            end if
            if(key=='--shadows'.or.key=='--sky'.or.key=='--detail'.or.key=='--closed')then
                if(key=='--closed')closed=.true.
                if(key=='--detail')detail=.true.
                if(key=='--sky')sky=.true.
                if(key=='--shadows')shadows=.true.
                i=i+1
                cycle
            end if
            if(key=='--field'.or.key=='--patch-local'.or.key=='--hdr'.or.key=='--perspective')then
                if(key=='--perspective')perspective=.true.
                if(key=='--hdr')hdr=.true.
                if(key=='--field')field=.true.
                if(key=='--patch-local')patch_local=.true.
                i=i+1
                cycle
            end if
            if(i==command_argument_count())call fail('Missing value for '//key)
            value=argument(i+1)
            if(len(value)==0.or.index(value,'--')==1)call fail('Missing value for '//key)
            select case(key)
            case('--spacing','--tolerance','--auto-fps','--aa')
                if(verify(value,'0123456789.eE+-')/=0)error stop 'Expected a numeric quality setting'
                select case(key)
                case('--spacing')
                    read(value,*,iostat=io)quality%spacing
                case('--tolerance')
                    read(value,*,iostat=io)quality%tolerance
                case('--auto-fps')
                    read(value,*,iostat=io)quality%target_fps
                    quality%auto_fps=.true.
                case default ! --aa
                    read(value,*,iostat=io)quality%samples
                    if(io==0)quality%render_samples=quality%samples
                end select
                if(io/=0)error stop 'Invalid numeric quality setting'
                if(.not.quality%valid())error stop 'Invalid quality setting (see --help)'
            case('--reflection','--transmission','--ray-depth')
                if(verify(value,'0123456789')/=0)error stop 'Expected an integer optical setting'
                read(value,*,iostat=io)n
                if(io/=0)error stop 'Invalid optical setting'
                if(n<1.or.n>100)error stop 'Expected 1 to 100 percent or a depth of 1 to 8'
                if(key=='--ray-depth'.and.n>max_ray_depth)error stop 'Expected ray depth 1 to 8'
                if(key=='--ray-depth')ray_depth=n
                if(key=='--reflection')reflection=n
                if(key=='--transmission')transmission=n
            case('--environment')
                panorama=value
            case('--project')
                project=value
            case('--area-samples')
                if(verify(value,'0123456789')/=0)error stop 'Expected 1 to 256 disk samples'
                read(value,*,iostat=io)area_samples
                if(io/=0)error stop 'Invalid sample count'
                if(area_samples<1.or.area_samples>max_area_samples)error stop 'Expected 1 to 256 disk samples'
                shadows=.true.
            case('--lights')
                if(verify(value,'0123456789')/=0)error stop 'Expected a positive source count'
                read(value,*,iostat=io)source_count
                if(io/=0)error stop 'Invalid source count'
                if(source_count<1)error stop 'Expected a positive source count'
            case('--light')
                if(value/='camera'.and.value/='point')error stop 'Expected camera or point'
                light=value
            case('--texture')
                projection=projection_code(value)
                if(projection<0)error stop 'Expected uv, planar, cylindrical, spherical, box, triplanar or uvw'
            case('--case')
                if(value/='all'.and.value/='fit'.and.value/='close')error stop 'Expected all, fit or close'
                filter=value
            case('--suite')
                suite=value
            case('--threads')
                counts=value
            case('--repeat')
                explicit_repeat=.true.
                if(verify(value,'0123456789')/=0)error stop 'Expected a positive repeat count'
                read(value,*,iostat=io)repeats
                if(io/=0)error stop 'Invalid repeat count'
                if(repeats<1)error stop 'Expected a positive repeat count'
            case('--csv')
                csv=value
            case('--stages')
                stages=value
            case('--capture')
                capture=value
            case default
                error stop 'Unknown option (see --help)'
            end select
            i=i+2
        end do
        if(.not.listing.and.len_trim(project)==0)call fail('Specify a project with --project FILE.fcad.')
        if(listing.and.len(suite)==0)suite='all'
        if(len(suite)>0)then
            if(specific)error stop 'Choose suite IDs or a single custom benchmark'
            if(.not.explicit_repeat)repeats=suite_repeats
        else if(len(counts)>0)then
            error stop 'Use --threads with --suite'
        end if
        if(sky.and.len(panorama)>0)error stop 'Choose either --sky or --environment'
        if(closed.and.transmission==0)error stop 'Use --closed with --transmission on volumes'
        if(shadows)source_count=max(source_count,1)
        if(projection==projection_uvw)field=.true.
        if((field.or.detail).and.projection<0)projection=projection_uv
        if(patch_local.and.(projection<=projection_uv.or.projection==projection_uvw)) then
          error stop 'Use --patch-local with a spatial --texture projection'
        end if
    end subroutine options

    function argument(i) result(text)
        integer,intent(in) :: i
        character(:),allocatable :: text
        integer :: n

        call get_command_argument(i,length=n)
        allocate(character(n)::text)
        call get_command_argument(i,text(:))
    end function argument

    ! Keep the measurement options, without copying private paths or output
    ! destinations into the command shown in a published figure.
    function measurement_arguments() result(args)
        character(:),allocatable :: args,token
        integer :: i

        args=''
        i=1
        do while(i<=command_argument_count())
            token=argument(i)
            i=i+1
            select case(token)
            case('--project','--csv','--stages','--capture')
                i=i+1
                cycle
            case('--environment')
                token='--environment "$environment"'
                i=i+1
            case default
                ! Preserve the option or its value as supplied.
            end select
            if(len(args)>0)args=args//' '
            args=args//token
        end do
    end function measurement_arguments

    subroutine stage_project()
        integer(c_int) :: input,rc
        character(:),allocatable :: path

        path=resolved_file_path(project)
        if(len(path)==0)call fail('Cannot find project file')
        input=open_regular(current_directory,path)
        if(input<0)call fail('Cannot open project file')
        rc=copy_open_file(input,snapshot)
        if(close_file(input)/=0)rc=-1
        if(rc/=0)call fail('Cannot copy project into the benchmark workspace')
    end subroutine stage_project

    ! One shared finish for every surface and volume in this temporary
    ! workspace. Prepare it before warm-up and keep the source project intact.
    subroutine apply_finish()
        use forcad_raster, only: raster_texture
        use studio_textures, only: intern_texture
        use studio_materials, only: material_definition,append_material,material_slots,generate_field,refresh_data_maps
        type(raster_texture) :: tile
        type(material_definition) :: material
        integer :: i,j,kind,id

        if(.not.field.and.projection>=0)then
            allocate(tile%pixels(512,512))
            do j=1,512
                do i=1,512
                    tile%pixels(i,j)=merge(int(z'ee9222'),int(z'1662b1'),mod((i-1)/64+(j-1)/64,2)==0)
                end do
            end do
        end if
        associate(model=>scene%document%scene,mapping=>material%mapping)
            material%name='Benchmark'
            material%value%rgb=255
            if(projection>=0)then
                mapping%projection=projection
                mapping%patch_local=patch_local
                if(projection==projection_uvw)then
                    mapping%repeat=.false.
                    call generate_field(material,'mix(u,v,w)',textures=model%textures,error=error)
                else if(field)then
                    call generate_field(material,'mix(u,v,noise(4*u,4*v))',textures=model%textures,error=error)
                else
                    call intern_texture(model%textures,tile,material%texture,error)
                end if
                if(len(error)>0)call fail(error)
                where(projection_lengths(projection))mapping%scale=model%radius/2
                if(projection==projection_cylindrical.or.projection==projection_spherical)mapping%origin=model%center
                if(any(projection_lengths(projection)))mapping%rotation=15
            end if
            if(len(light)>0)then
                material%value%roughness=40
                model%light=raster_light()
                if(light=='point')then
                    model%light%point=.true.
                    model%light%position=model%center+model%radius*[1.0_dp,-1.0_dp,1.5_dp]
                    model%light%range=2*model%radius
                end if
            end if
            if(detail)then
                material%detail%channel=[1,3,0,0,4,0]
                material%detail%strength(5)=0.025_dp
                material%detail%anisotropy=0.55_dp
                material%detail%clearcoat=0.25_dp
            end if
            material%detail%reflection=reflection*0.01_dp
            material%detail%transmission=transmission*0.01_dp
            material%detail%boundary=merge(1,0,closed)
            material%detail%ray_depth=ray_depth
            call append_material(model%library,material)
            if(detail)call refresh_data_maps(model%library,model%textures)
            id=material_slots(model%library)
            do kind=2,3
                if(.not.allocated(model%catalog(kind)%entries))cycle
                if(closed.and.kind==2)cycle
                associate(entries=>model%catalog(kind)%entries)
                    entries%material_id=id
                    do i=1,size(entries)
                        entries(i)%face_ids=0
                    end do
                end associate
            end do
        end associate
    end subroutine apply_finish

    subroutine add_environment()
        use studio_lights,only: environment_definition
        use studio_document,only: edit_environment
        type(environment_definition) :: item
        logical :: changed

        associate(env=>item%value)
            env%enabled=.true.
            env%background=.true.
            env%specular=.true.
            env%diffuse=.true.
            if(sky)then
                env%horizon=[0.6_dp,0.8_dp,1.1_dp]
                env%zenith=[0.05_dp,0.18_dp,0.6_dp]
                env%ground=[0.04_dp,0.025_dp,0.02_dp]
                env%rotation=15
                env%sun=.true.
                env%direction=[-1,2,1]
                env%diameter=10
                env%sun_intensity=12
            end if
        end associate
        if(sky)then
            changed=edit_environment(scene%document,item,error)
        else
            changed=edit_environment(scene%document,item,error,path=panorama)
        end if
        if(len(error)>0)call fail(error)
        if(changed)call scene%surface%setProperty('studioSceneNeedsPaint',1)
    end subroutine

    ! Scale the emitters with the model and hold their total power constant.
    ! Only this temporary document is modified. Installation is outside all timings.
    subroutine add_sources()
        use studio_lights,only: light_definition,light_slots
        use forcad_lights,only: light_point,light_disk
        use studio_units,only: display_length,unit_m
        type(light_definition),allocatable :: items(:)
        integer :: i,n,rc
        real(dp) :: angle,radius,metres

        associate(model=>scene%document%scene)
            n=light_slots(model%lights)
            if(source_count>huge(n)-n)call fail('Too many light sources')
            allocate(items(n+source_count),stat=rc)
            if(rc/=0)call fail('Could not allocate benchmark lights')
            if(n>0)items(:n)=model%lights%items
            radius=max(model%radius,tiny(1.0_dp))
            metres=display_length(radius,scene%document%model_unit,unit_m)
            do i=1,source_count
                angle=2*acos(-1.0_dp)*(i-1)/source_count
                items(n+i)%name='Benchmark light '//integer_text(n+i)
                associate(source=>items(n+i)%value)
                    source%kind=light_point
                    source%position=model%center+radius*[1.5_dp*cos(angle),1.5_dp*sin(angle),1.5_dp]
                    source%intensity=3*metres**2/source_count
                    source%cutoff=4*radius
                    source%shadows=shadows
                    if(area_samples>0)then
                        source%kind=light_disk
                        source%width=0.5_dp*radius
                        source%direction=model%center-source%position
                        source%intensity=source%intensity/(acos(-1.0_dp)*(metres/4)**2)
                        source%samples=area_samples
                    end if
                    if(.not.source%valid())call fail('Invalid light source for this model scale')
                end associate
            end do
            call move_alloc(items,model%lights%items)
        end associate
    end subroutine

    subroutine describe_project()
        integer :: kind,id

        project_name=project(last_path_separator(project)+1:)
        if(projection>=0)project_name=project_name//' ['//trim(projection_name(projection))//']'
        if(area_samples>0)then
            project_name=project_name//' [+'//integer_text(source_count)//' disks x '//integer_text(area_samples)//' samples]'
        else if(source_count>0)then
            project_name=project_name//' [+'//integer_text(source_count)//' point sources]'
        end if
        if(detail)project_name=project_name//' [detail]'
        if(reflection>0)project_name=project_name//' [reflection '//integer_text(reflection)//'%]'
        if(transmission>0)project_name=project_name//' [transmission '//integer_text(transmission)//'%]'
        if(closed)project_name=project_name//' [closed]'
        if(reflection+transmission>0)project_name=project_name//' [depth '//integer_text(ray_depth)//']'
        if(sky)project_name=project_name//' [sky]'
        if(len(panorama)>0)project_name=project_name//' [panorama]'
        if(shadows)project_name=project_name//' [shadows]'
        if(perspective)project_name=project_name//' [perspective]'
        if(field)project_name=project_name//' [field]'
        if(patch_local)project_name=project_name//' [patch local]'
        if(len(light)>0)project_name=project_name//' ['//light//' light]'
        if(scene%display%render)project_name=project_name//' [Render]'
        if(scene%display%render.and.scene%document%scene%light%hdr)project_name=project_name//' [HDR]'
        mesh_visible=has_visible_meshes(scene)
        patches=0
        if(meshes_only)then
            project_name=project_name//' [Meshes only]'
            return
        end if
        do kind=1,size(patches)
            associate(catalog=>scene%document%scene%catalog(kind))
                if(.not.allocated(catalog%entries))cycle
                do id=1,size(catalog%entries)
                    if(scene_patch_drawn(scene,kind,id))patches(kind)=patches(kind)+1
                end do
            end associate
        end do
    end subroutine describe_project

    subroutine prepare_outputs()
        character(:),allocatable :: compiler,stem
        logical :: exists

        ! Standalone profiling passes, including those started by the suite,
        ! only write the requested stage file.
        if(len(csv)==0.and.(len(suite)>0.or.len(stages)==0))then
            compiler=lowercase(compiler_version())
            stem=compiler(:verify(compiler//' ','abcdefghijklmnopqrstuvwxyz0123456789_-')-1)
            select case(stem)
            case('gcc','gfortran')
                stem='gnu'
            case('ifx','ifort')
                stem='intel'
            case('nvfortran','nvidia')
                stem='nvhpc'
            case('flang')
                if(index(compiler,'nvidia')>0)stem='nvhpc'
            case default
                if(len(stem)==0)stem='studio'
            end select
            csv=output_folder//'/'//stem//'.csv'
        end if
        if(len(stages)>0.and.stages==csv)call fail('Choose separate files for --stages and --csv')
        if(index(csv,output_folder//'/')==1.or.index(stages,output_folder//'/')==1)then
            if(.not.QDir_mkpath(output_folder))call fail('Cannot create '//output_folder)
        end if
        if(len(csv)==0)return
        inquire(file=csv,exist=exists)
        if(exists)call fail(csv//' already exists. Choose a new path with --csv FILE.')
    end subroutine prepare_outputs

    subroutine open_outputs()
        integer :: io

        if(len(capture)>0)then
            if(QDir_exists(capture))call fail('Capture directory already exists')
            if(.not.QDir_mkpath(capture))call fail('Cannot create capture directory')
        end if
        if(len(stages)>0)then
            open(newunit=stage_unit,file=stages,status='new',action='write',iostat=io)
            if(io/=0)call fail('Cannot create a new stage timing file')
            write(stage_unit,'(a)')'view,action,rep,frame,elapsed_ms,render_ms,mesh_projection_ms,cad_projection_ms,'// &
                'geometry_setup_ms,raster_ms,overlay_ms,other_render_ms,band_init_ms,band_faces_ms,band_lines_ms,band_resolve_ms,'// &
                'grid_coverage_ms,grid_shading_ms'
            allocate(scene%frame_stages)
        end if
        if(len(csv)==0)return
        open(newunit=unit,file=csv,status='new',action='write',iostat=io)
        if(io/=0)call fail('Cannot create CSV file '//csv)
        csv_prefix=quoted(compiler_version())//','//quoted(threads)//','
        csv_suffix=','//quoted(compiler_options())//','//quoted(studio_version)//','//quoted(project_name)//','// &
            quoted(measurement_arguments())//','
        write(unit,'(a)')'compiler,omp_num_threads,width,height,view,action,rep,frame,elapsed_ms,render_ms,peak_mib,'// &
            'options,studio_version,project,arguments,visible_curves,visible_surfaces,visible_volumes,'// &
            'mesh_visible,repeats,frames_per_action,samples_per_pixel,start_scale,projected_points,display_quads,'// &
            'spacing_px,tolerance_px,adaptive,target_fps,frame_samples_per_pixel,pixel_step'
    end subroutine open_outputs

    function quoted(text) result(field)
        character(*),intent(in) :: text
        character(:),allocatable :: field
        integer :: i
        field='"'
        do i=1,len_trim(text)
            if(text(i:i)=='"') field=field//'"'
            field=field//text(i:i)
        end do
        field=field//'"'
    end function

    subroutine run_view(view)
        character(*),intent(in) :: view
        character(5),parameter :: actions(*)=[character(5)::'orbit','zoom']
        real(dp),allocatable :: elapsed(:,:,:)
        integer :: reference(4,columns,rows),picks(4,columns,rows)
        integer :: rep,action,i
        real(dp) :: x,y,ms

        allocate(elapsed(frames,repeats,2))
        do rep=0,repeats
            scene%yaw=camera(1)
            scene%pitch=camera(2)
            scene%zoom=camera(3)
            scene%pan_x=camera(4)
            scene%pan_y=camera(5)
            call sync_viewport_orientation(scene)
            if(view=='close')call zoom_live_viewport(scene,4.0_dp,0.5_dp*width,0.5_dp*height)
            call settle()
            start_scale=scene%zoom/camera(3)
            x=0.52_dp*width
            y=0.60_dp*height
            call mouse(QEvent_MouseButtonPress,x,y,Qt_RightButton,Qt_RightButton)
            do action=1,2
                do i=1,frames
                    call measure_frame(action,i,x,y,ms)
                    if(rep==0)then
                        if(len(capture)>0)call save_frame(view,trim(actions(action)),i)
                    else
                        elapsed(i,rep,action)=ms
                        if(len(csv)>0)call record(view,trim(actions(action)),rep,i,ms)
                        if(len(stages)>0)call record_stages(view,trim(actions(action)),rep,i,ms)
                    end if
                end do
                if(action==1)call mouse(QEvent_MouseButtonRelease,x,y,Qt_RightButton,Qt_NoButton)
                call settle()
                if(rep==0.and.len(capture)>0)call save_frame(view,'rest-'//trim(actions(action)),1)
            end do
            call sample_picks(picks)
            if(rep==0)then
                reference=picks
                if(len(capture)>0)call save_picks(view,picks)
            else if(any(reference/=picks))then
                call fail('Picking changed between passes')
            end if
        end do
        do action=1,2
            call report(view,actions(action),reshape(elapsed(:,:,action),[frames*repeats]))
        end do
        print '(a,i0,a,i0,a)',trim(view)//' picks ',count(reference(1,:,:)>0),' hits at ',columns*rows,' positions, repeatable'
        flush(output_unit)
    end subroutine run_view

    subroutine settle()
        integer(int64) :: start,now

        call scene%surface%update()
        call system_clock(start)
        do
            call QApplication_processEvents()
            call system_clock(now)
            if(now-start>300*rate)call fail('Timed out waiting for viewport refinement')
            if(now-start>=rate/2.and..not.display_refinement_pending(scene).and..not.scene%viewport_frame_is_preview.and. &
                .not.scene%surface%boolProperty('studioSceneNeedsPaint'))exit
            call QThread_msleep(5)
        end do
        if(scene%viewport_frame%isNull())call fail('No viewport frame')
        if(viewport_sample_count(scene)/=still_samples.or.viewport_raster_step(scene,[width,height])/=1)then
            call fail('Viewport did not restore full detail')
        end if
        if(sky.or.len(panorama)>0)then
            if(.not.allocated(scene%display_cache%lights))call fail('No environment lighting')
            associate(cache=>scene%display_cache%lights)
                if(cache%sky_failed.or..not.allocated(cache%environment))call fail('Environment preparation failed')
                if(len(panorama)>0.and.cache%environment%generation/=1)call fail('Panorama filter was rebuilt')
            end associate
        end if
        if(shadows.or.reflection+transmission>0)then
            if(.not.allocated(scene%display_cache%lights))call fail('No prepared lighting')
            associate(cache=>scene%display_cache%lights)
                if(allocated(cache%visibility_warning))call fail(cache%visibility_warning)
                if(cache%unsupported_boundary)call unavailable('ambiguous volume boundary')
                if(.not.allocated(cache%shadows))call fail('No visibility cache')
                if(cache%shadows%index%count()==0)call unavailable('no visible quads to trace')
            end associate
        end if
    end subroutine settle

    subroutine mouse(kind,x,y,button,buttons)
        integer,intent(in) :: kind,button,buttons
        real(dp),intent(in) :: x,y
        type(QMouseEvent) :: event
        logical :: delivered

        event=QMouseEvent(kind,x,y,button,buttons=buttons)
        delivered=QCoreApplication_sendEvent(scene%surface,event)
        call event%delete()
        if(.not.delivered)call fail('Viewport did not accept a mouse event')
    end subroutine mouse

    subroutine measure_frame(action,i,x,y,ms)
        integer,intent(in) :: action,i
        real(dp),intent(inout) :: x,y
        real(dp),intent(out) :: ms
        type(QWheelEvent) :: wheel
        integer(int64) :: before,start,now
        real(dp) :: yaw,zoom
        logical :: delivered

        before=scene%last_frame
        yaw=scene%yaw
        zoom=scene%zoom
        call system_clock(start)
        if(action==1)then
            x=x+6.0_dp
            y=y+2.0_dp
            call mouse(QEvent_MouseMove,x,y,Qt_NoButton,Qt_RightButton)
            if(scene%yaw==yaw)call fail('Orbit did not move the camera')
        else
            wheel=QWheelEvent(x,y,0,merge(30,-30,mod(i,2)==1))
            delivered=QCoreApplication_sendEvent(scene%surface,wheel)
            call wheel%delete()
            if(.not.delivered.or.scene%zoom==zoom)call fail('Wheel did not zoom the camera')
        end if
        do
            call QApplication_processEvents()
            call system_clock(now)
            if(scene%last_frame/=before)exit
            if(now-start>30*rate)call fail('Navigation did not paint a new frame')
            call QThread_msleep(1)
        end do
        ms=1000.0_dp*real(now-start,dp)/rate
        if(.not.quality%auto_fps.and.(scene%viewport_frame_is_preview.or. &
            scene%frame_workload%samples/=still_samples.or.scene%frame_workload%pixel_step/=1))then
            call fail('Viewport quality changed')
        end if
    end subroutine measure_frame

    subroutine sample_picks(picks)
        integer,intent(out) :: picks(4,columns,rows)
        integer :: i,j

        do j=1,rows
            do i=1,columns
                if(meshes_only)then
                    call pick_mesh_cell(scene,real(width,dp)*i/(columns+1),real(height,dp)*j/(rows+1), &
                        picks(1,i,j),picks(2,i,j),picks(3,i,j),picks(4,i,j))
                else
                    call pick_scene_patch(scene,real(width,dp)*i/(columns+1),real(height,dp)*j/(rows+1), &
                        picks(1,i,j),picks(2,i,j),picks(3,i,j),picks(4,i,j))
                end if
            end do
        end do
    end subroutine sample_picks

    subroutine save_frame(view,action,i)
        character(*),intent(in) :: view,action
        integer,intent(in) :: i
        character(8) :: number

        write(number,'(i0)')i
        if(.not.scene%viewport_frame%save(capture//'/'//view//'-'//action//'-'//trim(number)//'.png'))then
            call fail('Cannot save a viewport frame')
        end if
    end subroutine save_frame

    subroutine save_picks(view,picks)
        character(*),intent(in) :: view
        integer,intent(in) :: picks(4,columns,rows)
        integer :: io,file,i,j

        open(newunit=file,file=capture//'/'//view//'-picks.csv',status='new',action='write',iostat=io)
        if(io/=0)call fail('Cannot create pick results')
        if(meshes_only)then
            write(file,'(a)')'column,row,mesh,part,cell,face'
        else
            write(file,'(a)')'column,row,kind,variant,element,number'
        end if
        do j=1,rows
            do i=1,columns
                write(file,'(*(i0,:,","))')i,j,picks(:,i,j)
            end do
        end do
        close(file)
    end subroutine save_picks

    subroutine record(view,action,rep,i,ms)
        character(*),intent(in) :: view,action
        integer,intent(in) :: rep,i
        real(dp),intent(in) :: ms

        write(unit,'(a,2(i0,","),a,2(i0,","),2(f0.6,","),f0.3,a,7(i0,","),f0.6,2(",",i0),6(",",g0))')csv_prefix,width,height,view//','//action//',', &
            rep,i,ms,scene%canvas_gesture%frame_time_ms,real(benchmark_peak_bytes(),dp)/1048576,csv_suffix, &
            patches,merge(1,0,mesh_visible),repeats,frames,still_samples,start_scale, &
            scene%frame_workload%projected_points,scene%frame_workload%display_quads, &
            quality%spacing,quality%tolerance,merge(1,0,quality%adaptive),merge(quality%target_fps,0.0_dp,quality%auto_fps), &
            scene%frame_workload%samples,scene%frame_workload%pixel_step
    end subroutine record

    subroutine record_stages(view,action,rep,i,ms)
        character(*),intent(in) :: view,action
        integer,intent(in) :: rep,i
        real(dp),intent(in) :: ms
        real(dp) :: wall(5),render

        render=scene%canvas_gesture%frame_time_ms
        associate(t=>scene%frame_stages)
            wall=real([t%mesh,t%patches,t%geometry,t%raster,t%overlay],dp)*(1000.0_dp/rate)
            write(stage_unit,'(a,",",a,2(",",i0),14(",",f0.6))')view,action,rep,i,ms,render,wall,render-sum(wall), &
                real(t%bands,dp)*(1000.0_dp/rate)
        end associate
    end subroutine record_stages

    subroutine report(view,action,data)
        character(*),intent(in) :: view,action
        real(dp),intent(in) :: data(:)
        real(dp),allocatable :: sorted(:)
        real(dp) :: value,median
        integer :: i,j,n

        sorted=data
        n=size(sorted)
        do i=2,n
            value=sorted(i)
            j=i
            do while(j>1)
                if(sorted(j-1)<=value)exit
                sorted(j)=sorted(j-1)
                j=j-1
            end do
            sorted(j)=value
        end do
        median=0.5_dp*(sorted((n+1)/2)+sorted(n/2+1))
        write(*,'(a,t10,a,t20,i6,3f13.2)')view,action,n,median,sorted(ceiling(0.95_dp*n)),1000.0_dp*n/sum(data)
    end subroutine report

    subroutine finish()
        if(started)then
            call scene%viewport_frame%delete()
            call finish_display_refinement(scene)
            call finish_studio_assistant()
            call scene%window%delete()
            call app%delete()
            call finish_history_storage()
        end if
        call directory%delete()
    end subroutine finish

    subroutine unavailable(message)
        character(*),intent(in) :: message

        write(error_unit,'(a)')'studio_benchmark: skip '//message
        call finish()
        stop 2,quiet=.true.
    end subroutine

    subroutine fail(message)
        character(*),intent(in) :: message

        write(error_unit,'(a)')'studio_benchmark: '//message
        call finish()
        stop 1,quiet=.true.
    end subroutine fail
end program studio_benchmark
