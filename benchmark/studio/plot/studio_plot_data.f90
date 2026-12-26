!> A comparison consists of a matched set of configurations for every build.
!> Only one configuration's frame times are retained while reading a suite.
module studio_plot_data
    use, intrinsic :: iso_fortran_env, only: dp=>real64, i64=>int64, iostat_end
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
    use studio_plot_cli, only: fail,input_t
    use studio_plot_str, only: int_to_str,setting_text,parse_int,parse_i64,parse_real,to_lower
    use studio_plot_csv, only: parse_csv_line,strip_utf8_bom
    use studio_plot_re, only: detect_compiler
    implicit none
    private
    public :: read_comparison,comparison_t,stage_names,stage_count,motions,settings_equal

    character(*),parameter :: motions(*)=[character(13)::'Fit / orbit','Fit / zoom','Close / orbit','Close / zoom']
    character(*),parameter :: stage_names(*)=[character(16)::'Mesh projection','CAD projection','Geometry setup', &
        'Rasterization','Overlays','Other rendering','Initialization','Faces','Lines','Resolve','Grid coverage','Grid shading']
    integer,parameter :: stage_count=size(stage_names)
    character(*),parameter :: stage_headers(*)=[character(24)::'mesh_projection_ms','cad_projection_ms', &
        'geometry_setup_ms','raster_ms','overlay_ms','other_render_ms','band_init_ms','band_faces_ms', &
        'band_lines_ms','band_resolve_ms','grid_coverage_ms','grid_shading_ms']

    type :: settings_t
        character(len=1024) :: project = ""
        character(len=64)  :: studio_version = ""
        character(len=32)  :: omp_num_threads = ""
        integer :: width = 0, height = 0
        integer :: visible_curves = 0, visible_surfaces = 0, visible_volumes = 0
        integer :: mesh_visible = 0
        integer :: repeats = 0, frames_per_action = 0, samples_per_pixel = 0
        real(dp) :: spacing = 0.0_dp, tolerance = 0.0_dp, target_fps = 0.0_dp
        integer :: adaptive = 0
    end type settings_t

    type :: run_t
        type(settings_t) :: settings
        character(256) :: compiler=''
        character(4096) :: options=''
        character(64) :: name='',version='',id='',category=''
        character(1024) :: label=''
        character(:),allocatable :: arguments
        logical :: present_view(2)=.false.,profiled=.false.
        real(dp) :: scale(2)=0,peak=0,fps(4)=0,low(4)=0,high(4)=0,latency(3)=0,stage(stage_count)=0
        integer :: samples(2)=[huge(1),0],step(2)=[huge(1),0]
        integer(i64) :: points(2)=0,quads(2)=0
    end type

    type :: comparison_t
        type(run_t),allocatable :: run(:)
        integer,allocatable :: at(:,:) ! build, configuration -> index in run
        character(:),allocatable :: project
        logical :: show(4)=.false.
        integer :: frames=0
    end type

contains

    pure logical function settings_equal(a, b, ignore_threads)
        type(settings_t), intent(in) :: a, b
        logical, intent(in), optional :: ignore_threads
        logical :: check_threads
        check_threads = .true.
        if (present(ignore_threads)) check_threads = .not. ignore_threads
        settings_equal = (trim(a%project) == trim(b%project)) .and. &
                         (trim(a%studio_version) == trim(b%studio_version)) .and. &
                         (.not.check_threads .or. a%omp_num_threads == b%omp_num_threads) .and. &
                         (a%width == b%width) .and. (a%height == b%height) .and. &
                         (a%visible_curves == b%visible_curves) .and. &
                         (a%visible_surfaces == b%visible_surfaces) .and. &
                         (a%visible_volumes == b%visible_volumes) .and. &
                         (a%mesh_visible == b%mesh_visible) .and. &
                         (a%repeats == b%repeats) .and. &
                         (a%frames_per_action == b%frames_per_action) .and. &
                         (a%spacing == b%spacing) .and. (a%tolerance == b%tolerance) .and. &
                         (a%adaptive == b%adaptive) .and. (a%target_fps == b%target_fps) .and. &
                         (a%samples_per_pixel == b%samples_per_pixel)
    end function settings_equal

    function project_name(label) result(name)
        character(*),intent(in) :: label
        character(:),allocatable :: name
        integer :: k
        name=trim(label)
        k=index(to_lower(name),'.fcad [',back=.true.)
        if(k>0)name=name(:k+4)
    end function

    subroutine read_comparison(files,view,action,report)
        type(input_t),intent(in) :: files(:)
        character(*),intent(in) :: view,action
        type(comparison_t),intent(out) :: report
        integer,allocatable :: builds(:),cases(:),bi(:),ci(:)
        integer :: i,b,c,nb,nc,n
        logical :: wanted(4)

        allocate(report%run(size(files)))
        wanted=[view/='close',view/='close',view/='fit',view/='fit'].and. &
               [action/='zoom',action/='orbit',action/='zoom',action/='orbit']
        n=0
        do i=1,size(files)
            call read_file(files(i),wanted,report%run,n)
        end do
        allocate(builds(n),cases(n),bi(n),ci(n))
        nb=0
        nc=0
        associate(first=>report%run(1)%settings)
            report%project=project_name(first%project)
            report%show=wanted.and.report%run(1)%present_view([1,1,2,2])
            report%frames=count(report%show)*first%repeats*first%frames_per_action
            do i=1,n
                associate(r=>report%run(i),s=>report%run(i)%settings)
                    if(project_name(s%project)/=report%project)call fail('Use one project per figure.')
                    if(s%studio_version/=first%studio_version.or.s%width/=first%width.or.s%height/=first%height.or. &
                       s%repeats/=first%repeats.or.s%frames_per_action/=first%frames_per_action) then
                      call fail('Match the Studio version, viewport, repeats and frame counts.')
                    end if
                    if(any((wanted.and.[r%present_view(1),r%present_view(1),r%present_view(2),r%present_view(2)]) &
                        .neqv.report%show))call fail('Use matching views for all measurements.')
                    do b=1,nb
                        if(r%compiler==report%run(builds(b))%compiler.and.r%options==report%run(builds(b))%options)exit
                    end do
                    if(b>nb)then
                        nb=b
                        builds(b)=i
                    end if
                    do c=1,nc
                        associate(other=>report%run(cases(c)))
                            if(other%id/=r%id)cycle
                            if(.not.settings_equal(s,other%settings))then
                                if(len_trim(r%id)>0)call fail('Mismatched settings for '//trim(r%id))
                                cycle
                            end if
                            if(any(abs(other%scale-r%scale)>1.0e-9_dp.and.[any(report%show(1:2)),any(report%show(3:4))])) then
                              call fail('Use matching starting zoom levels.')
                            end if
                            if((r%profiled.neqv.other%profiled).or.r%category/=other%category.or.r%label/=other%label) then
                              call fail('Mismatched configuration labels or profiles.')
                            end if
                            exit
                        end associate
                    end do
                    if(c>nc)then
                        nc=c
                        cases(c)=i
                    end if
                    bi(i)=b
                    ci(i)=c
                end associate
            end do
        end associate
        if(int(nb,i64)*nc>n)call fail('Supply the same configurations for every compiler build.')
        allocate(report%at(nb,nc),source=0)
        do i=1,n
            if(report%at(bi(i),ci(i))/=0)call fail('Duplicate build and configuration.')
            report%at(bi(i),ci(i))=i
        end do
        if(any(report%at==0))call fail('Incomplete compiler comparison.')
    end subroutine

    subroutine read_file(file,wanted,runs,nruns)
        type(input_t),intent(in) :: file
        logical,intent(in) :: wanted(4)
        type(run_t),allocatable,intent(inout) :: runs(:)
        integer,intent(inout) :: nruns
        integer,parameter :: max_cols=48
        character(*),parameter :: names(*)=[character(32):: &
            'compiler','options','view','action','rep','frame','elapsed_ms','render_ms','peak_mib','start_scale', &
            'projected_points','display_quads','project','studio_version','omp_num_threads','width','height', &
            'visible_curves','visible_surfaces','visible_volumes','mesh_visible','repeats','frames_per_action', &
            'samples_per_pixel','spacing_px','tolerance_px','adaptive','target_fps','frame_samples_per_pixel','pixel_step']
        character(4096),allocatable :: fields(:),hdr(:),st(:)
        character(16384) :: line
        character(64) :: id
        character(len(file%path)) :: path
        integer :: u,ios,n_hdr,n_f,col_idx(size(names)),iv,ia,rep,frame,m,j,ns,step,stage_unit,nstage,offset,args_col
        integer(i64) :: pts,quads,bytes
        real(dp) :: elapsed,render_t,rss,scale_val,value
        real(dp),allocatable :: times(:,:,:)
        type(settings_t) :: cur_s
        type(run_t) :: r
        type(run_t),allocatable :: grown(:)
        logical :: suite,profile

        path=file%path
        profile=len(file%stages)>0
        allocate(fields(max_cols),hdr(max_cols),st(max_cols))
        open(newunit=u,file=path,status='old',action='read',iostat=ios)
        if(ios/=0)call fail('Cannot open '//path)
        inquire(unit=u,size=bytes)
        read(u,'(a)',iostat=ios)line
        if(ios/=0)call fail('Empty file '//path)
        call strip_utf8_bom(line)
        call parse_csv_line(line,hdr,n_hdr)
        do j=1,size(names)
            col_idx(j)=findloc(hdr(:n_hdr),names(j),dim=1)
            if(col_idx(j)==0)call fail(path//': missing '//trim(names(j)))
        end do
        offset=findloc(hdr(:n_hdr),'case_id',dim=1)
        suite=offset>0
        args_col=findloc(hdr(:n_hdr),'arguments',dim=1)
        if(suite)then
            args_col=findloc(hdr(:n_hdr),'suite_arguments',dim=1)
            if(offset+2/=n_hdr)call fail(path//': missing suite metadata')
            if(hdr(offset+1)/='category'.or.hdr(offset+2)/='setting')call fail(path//': invalid suite metadata')
        end if
        if(profile)then
            open(newunit=stage_unit,file=file%stages,status='old',action='read',iostat=ios)
            if(ios/=0)call fail('Cannot open '//file%stages)
            read(stage_unit,'(a)',iostat=ios)line
            if(ios/=0)call fail('Missing stage header')
            call parse_csv_line(line,st,nstage)
            if(nstage/=6+stage_count+merge(3,0,suite))call fail('Mismatched stage header')
            if(any(st(:6)/=names(3:8)).or.any(st(7:6+stage_count)/=stage_headers))call fail('Invalid stage columns')
            if(suite)then
                if(any(st(nstage-2:nstage)/=hdr(offset:n_hdr)))call fail('Invalid stage metadata')
            end if
        end if
        do
            read(u,'(a)',iostat=ios)line
            if(ios==iostat_end)exit
            if(ios/=0)call fail(path//': error reading CSV')
            if(len_trim(line)==0)cycle
            call parse_csv_line(line,fields,n_f)
            if(n_f/=n_hdr)call fail(path//': malformed CSV row')
            id=''
            if(suite)then
                id=trim(fields(offset))
                if(len_trim(id)==0)call fail(path//': missing configuration ID')
            end if
            cur_s%project = trim(fields(col_idx(13)))
            cur_s%studio_version = trim(fields(col_idx(14)))
            cur_s%omp_num_threads = trim(fields(col_idx(15)))
            call parse_int(fields(col_idx(16)), cur_s%width, path)
            call parse_int(fields(col_idx(17)), cur_s%height, path)
            call parse_int(fields(col_idx(18)), cur_s%visible_curves, path)
            call parse_int(fields(col_idx(19)), cur_s%visible_surfaces, path)
            call parse_int(fields(col_idx(20)), cur_s%visible_volumes, path)
            call parse_int(fields(col_idx(21)), cur_s%mesh_visible, path)
            call parse_int(fields(col_idx(22)), cur_s%repeats, path)
            call parse_int(fields(col_idx(23)), cur_s%frames_per_action, path)
            call parse_int(fields(col_idx(24)), cur_s%samples_per_pixel, path)
            call parse_real(fields(col_idx(25)), cur_s%spacing, path)
            call parse_real(fields(col_idx(26)), cur_s%tolerance, path)
            call parse_int(fields(col_idx(27)), cur_s%adaptive, path)
            call parse_real(fields(col_idx(28)), cur_s%target_fps, path)
            if (.not.all(ieee_is_finite([cur_s%spacing,cur_s%tolerance,cur_s%target_fps])))call fail(path//": nonfinite setting")
            if (min(cur_s%spacing, cur_s%tolerance) <= 0 .or. cur_s%target_fps < 0 .or. &
                .not. any(cur_s%adaptive == [0, 1])) call fail(path//": invalid viewport settings")

            if(id/=r%id.and.allocated(times))call finish_case()
            if(.not.allocated(times))then
                r=run_t(settings=cur_s)
                r%compiler=trim(fields(col_idx(1)))
                r%options=fields(col_idx(2))
                if(args_col>0)r%arguments=trim(fields(args_col))
                r%id=id
                r%profiled=profile
                if(suite)then
                    r%category=trim(fields(offset+1))
                    r%label=trim(fields(offset+2))
                end if
                if(len_trim(r%compiler)==0.or.len_trim(cur_s%project)==0.or.len_trim(cur_s%studio_version)==0.or. &
                    min(cur_s%width,cur_s%height,cur_s%repeats,cur_s%frames_per_action,cur_s%samples_per_pixel)<1.or. &
                    int(cur_s%repeats,i64)*cur_s%frames_per_action>bytes/32)call fail(path//': invalid run metadata')
                allocate(times(cur_s%frames_per_action,cur_s%repeats,4),source=0.0_dp)
            end if
            if(r%compiler/=fields(col_idx(1)).or.r%options/=fields(col_idx(2)).or. &
                .not.settings_equal(r%settings,cur_s))call fail(path//': inconsistent compiler or settings')
            if(args_col>0)then
                if(r%arguments/=fields(args_col))call fail(path//': inconsistent benchmark arguments')
            end if
            if(suite)then
                if(r%category/=fields(offset+1).or.r%label/=fields(offset+2))call fail(path//': inconsistent labels')
            end if
            select case (trim(fields(col_idx(3))))
            case ("fit");   iv = 1
            case ("close"); iv = 2
            case default;   call fail(path//": unknown view "//trim(fields(col_idx(3))))
            end select

            select case (trim(fields(col_idx(4))))
            case ("orbit"); ia = 1
            case ("zoom");  ia = 2
            case default;   call fail(path//": unknown action "//trim(fields(col_idx(4))))
            end select

            call parse_int(fields(col_idx(5)), rep, path)
            call parse_int(fields(col_idx(6)), frame, path)
            call parse_real(fields(col_idx(7)), elapsed, path)
            call parse_real(fields(col_idx(8)), render_t, path)
            call parse_real(fields(col_idx(9)), rss, path)
            call parse_real(fields(col_idx(10)), scale_val, path)
            call parse_i64(fields(col_idx(11)), pts, path)
            call parse_i64(fields(col_idx(12)), quads, path)

            if (.not. ieee_is_finite(scale_val) .or. scale_val <= 0.0_dp) then
                call fail(path//": invalid starting zoom")
            end if
            if (.not. r%present_view(iv)) then
                r%present_view(iv) = .true.
                r%scale(iv) = scale_val
            else if (abs(r%scale(iv) - scale_val) > 1.0e-9_dp) then
                call fail(path//": inconsistent starting zoom")
            end if

            if (.not. ieee_is_finite(elapsed) .or. .not. ieee_is_finite(render_t) .or. &
                .not. ieee_is_finite(rss) .or. elapsed <= 0.0_dp .or. render_t < 0.0_dp) then
                call fail(path//": invalid timing or memory value")
            end if

            if(rep<1.or.rep>size(times,2).or.frame<1.or.frame>size(times,1))call fail(path//': frame index out of range')
            if(min(pts,quads)<0)call fail(path//': negative render count')
            m=2*(iv-1)+ia
            if(times(frame,rep,m)>0)call fail(path//': duplicate frame')
            times(frame,rep,m)=elapsed
            r%peak=max(r%peak,rss)
            if(profile)then
                read(stage_unit,'(a)',iostat=ios)line
                if(ios/=0)call fail('Incomplete stage data for '//path)
                call parse_csv_line(line,st,n_f)
                if(n_f/=nstage.or.any(st(:4)/=fields(col_idx(3:6))))call fail('Stage rows do not match '//path)
                if(suite)then
                    if(any(st(nstage-2:nstage)/=fields(offset:n_hdr)))call fail('Wrong stage configuration for '//path)
                end if
                do j=1,stage_count
                    call parse_real(st(j+6),value,file%stages)
                    if(.not.ieee_is_finite(value))call fail('Invalid stage time')
                    if(wanted(m))r%stage(j)=r%stage(j)+value
                end do
            end if
            if(.not.wanted(m))cycle
            call parse_int(fields(col_idx(29)),ns,path)
            call parse_int(fields(col_idx(30)),step,path)
            if(min(ns,step)<1)call fail(path//': invalid frame sampling')
            r%samples=[min(r%samples(1),ns),max(r%samples(2),ns)]
            r%step=[min(r%step(1),step),max(r%step(2),step)]
            r%points(iv)=r%points(iv)+pts
            r%quads(iv)=r%quads(iv)+quads
        end do
        if(.not.allocated(times))call fail(path//': no measurements')
        call finish_case()
        close(u)
        if(profile)then
            read(stage_unit,'(a)',iostat=ios)line
            if(ios/=iostat_end)call fail('Excess stage rows for '//path)
            close(stage_unit)
        end if
    contains
        subroutine finish_case()
            real(dp),allocatable :: pooled(:),rate(:)
            integer :: a,n,per_action
            per_action=size(times,1)*size(times,2)
            allocate(pooled(size(times)))
            n=0
            do a=1,4
                if(.not.r%present_view((a+1)/2))cycle
                if(any(times(:,:,a)<=0))call fail(path//': incomplete pass')
                if(.not.wanted(a))cycle
                pooled(n+1:n+per_action)=reshape(times(:,:,a),[per_action])
                n=n+per_action
                rate=1000.0_dp*size(times,1)/sum(times(:,:,a),dim=1)
                r%low(a)=minval(rate)
                r%high(a)=maxval(rate)
                r%fps(a)=1000.0_dp*per_action/sum(times(:,:,a))
            end do
            if(n==0)call fail(path//': requested view not measured')
            call percentiles(pooled(:n),r%latency)
            r%stage=r%stage/n
            deallocate(times)
            call detect_compiler(trim(r%compiler),trim(r%options),r%name,r%version)
            if(nruns==size(runs))then
                allocate(grown(2*nruns))
                grown(:nruns)=runs
                call move_alloc(grown,runs)
            end if
            nruns=nruns+1
            runs(nruns)=r
        end subroutine
    end subroutine

    subroutine percentiles(values,latency)
        real(dp),intent(inout) :: values(:)
        real(dp),intent(out) :: latency(3)
        integer :: gap,i,j,n
        real(dp) :: value
        n=size(values)
        gap=n/2
        do while(gap>0)
            do i=gap+1,n
                value=values(i)
                j=i
                do while(j>gap)
                    if(values(j-gap)<=value)exit
                    values(j)=values(j-gap)
                    j=j-gap
                end do
                values(j)=value
            end do
            gap=gap/2
        end do
        latency=[0.5_dp*(values((n+1)/2)+values(n/2+1)),values(ceiling(0.95_dp*n)),values(ceiling(0.99_dp*n))]
    end subroutine
end module studio_plot_data
