program forcad_benchmark
    use, intrinsic :: iso_fortran_env, only: int64, real64, compiler_version, compiler_options, error_unit
    use benchmark_timing, only: measurement
    use benchmark_modeling, only: construction,evaluation,measures,edit_patch,fitting,projection,mesh,export_geometry, &
        lattice_scope,volume_measure
    use benchmark_analysis, only: assembly,sensitivity,poisson
    implicit none
    character(len=24), parameter :: cases(*)=[character(len=24) :: 'revolve','extrude','sweep','loft','evaluate','measure', &
        'refine','coarsen','split-section','fit-curve-bspline','fit-curve-nurbs','fit-surface-bspline','fit-surface-nurbs', &
        'fit-volume-bspline','fit-volume-nurbs','nearest-grid','project-surface','locate-volume','assembly','mesh-volume', &
        'mesh-multipatch','sensitivity','iga-assembly','iga-solve','export-iges','export-vtk','lattice-full','lattice-member', &
        'volume-measure']
    character(:),allocatable :: filter,size_name,option,value,csv,environment,metadata
    character(80) :: threads
    integer :: scale,repeats,arg,index_case,io,unit,matched
    integer(int64) :: clock_rate
    logical :: failed

    filter='all'
    size_name='small'
    csv=''
    repeats=5
    arg=1
    do while(arg<=command_argument_count())
        option=argument(arg)
        select case(option)
        case('--help')
            print '(a)', 'forcad_benchmark [--case NAME] [--size small|medium|large] [--repeat N] [--csv NEW_FILE]', &
                'Groups: all (in-memory), construction, editing, fitting, projection, mesh, iga, exchange, lattice.'
            print '(a)', (trim(cases(index_case)),index_case=1,size(cases))
            stop
        case('--quick')
            size_name='small'
        case('--full')
            size_name='large'
        case('--case','--size','--csv','--repeat')
            arg=arg+1
            if(arg>command_argument_count()) error stop 'Missing option value'
            value=argument(arg)
            select case(option)
            case('--case')
                filter=value
            case('--size')
                size_name=value
            case('--csv')
                csv=value
                if(len(csv)==0) error stop 'Missing CSV filename'
            case('--repeat')
                if(len(value)==0.or.verify(value,'0123456789')/=0) error stop 'Expected positive repeat count'
                read(value,*,iostat=io) repeats
                if(io/=0.or.repeats<1) error stop 'Expected positive repeat count'
            case default
                error stop 'Unknown option value'
            end select
        case default
            error stop 'Unknown option (see --help)'
        end select
        arg=arg+1
    end do
    select case(size_name)
    case('small')
        scale=1
    case('medium')
        scale=2
    case('large')
        scale=4
    case default
        error stop 'Unknown size (see --help)'
    end select
    call system_clock(count_rate=clock_rate)
    if(clock_rate<=0) error stop 'A wall clock is required'
    call get_environment_variable('OMP_NUM_THREADS',threads,status=io)
    if(io/=0) threads='runtime-default'
    environment=trim(threads)
    metadata=quoted(compiler_version())//','//quoted(compiler_options())//','//quoted(environment)
    matched=count([(selected(trim(cases(index_case))),index_case=1,size(cases))])
    if(matched==0) error stop 'Unknown case or group (see --help)'
    if(len(csv)>0) then
        open(newunit=unit,file=csv,status='new',action='write',iostat=io)
        if(io/=0) error stop 'Cannot create a new CSV file'
        write(unit,'(a)') 'compiler,options,omp_num_threads,size,case,rep,batch,work,seconds,'// &
            'units_per_second,max_error,rms_error,tolerance,passed'
    end if
    print '(a)', compiler_version(), 'size='//size_name//'  OMP_NUM_THREADS='//environment
    print '(a)', 'Case                      Work   Median ms      Min ms      P95 ms      Max ms      Units/s    Max error  Check'
    failed=.false.
    do index_case=1,size(cases)
        if(selected(trim(cases(index_case)))) call report(trim(cases(index_case)))
    end do
    if(len(csv)>0) close(unit)
    if(failed) error stop 'Benchmark accuracy check failed'
contains
    function argument(i) result(text)
        integer,intent(in) :: i
        character(:),allocatable :: text
        integer :: n
        call get_command_argument(i,length=n)
        allocate(character(n)::text)
        call get_command_argument(i,text(:))
    end function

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

    logical function selected(name)
        character(*),intent(in) :: name
        select case(filter)
        case('all')
            selected=index(name,'export-')/=1.and.index(name,'lattice-')/=1.and.name/='volume-measure'
        case('construction')
            selected=any(cases(1:4)==name)
        case('editing')
            selected=any(cases(7:9)==name)
        case('fitting')
            selected=index(name,'fit-')==1
        case('projection')
            selected=any(cases(16:18)==name)
        case('mesh','iga','lattice')
            selected=index(name,filter//'-')==1
        case('exchange')
            selected=index(name,'export-')==1
        case default
            selected=filter==name
        end select
    end function

    subroutine sample(name,m)
        character(*),intent(in) :: name
        type(measurement),intent(out) :: m
        select case(name)
        case('revolve','extrude','sweep','loft')
            call construction(name,m)
        case('evaluate')
            call evaluation(scale,m)
        case('measure')
            call measures(m)
        case('volume-measure')
            call volume_measure(scale,m)
        case('refine','coarsen','split-section')
            call edit_patch(name,scale,m)
        case('nearest-grid','project-surface','locate-volume')
            call projection(name,scale,m)
        case('assembly','mesh-multipatch')
            call assembly(name,scale,m)
        case('mesh-volume')
            call mesh(scale,m)
        case('lattice-full','lattice-member')
            call lattice_scope(name,scale,m)
        case('sensitivity')
            call sensitivity(m)
        case('iga-assembly','iga-solve')
            call poisson(name,m)
        case('export-iges','export-vtk')
            call export_geometry(name,scale,m)
        case default
            call fitting(name,scale,m)
        end select
    end subroutine

    subroutine report(name)
        character(*),intent(in) :: name
        type(measurement) :: m
        real(real64) :: times(repeats),median,worst,sample_error,t,one_run,rms
        integer(int64) :: start,finish,ticks
        integer :: batch,i,j,k,p95_rank
        logical :: ok
        call system_clock(start)
        call sample(name,m)
        call system_clock(finish)
        one_run=real(max(1_int64,finish-start),real64)/clock_rate
        batch=max(1,ceiling(min(0.01_real64/one_run,0.0005_real64*clock_rate/max(1_int64,m%ticks))))
        worst=m%error
        do i=1,repeats
            ticks=0
            sample_error=0
            rms=0
            do j=1,batch
                call sample(name,m)
                ticks=ticks+m%ticks
                sample_error=max(sample_error,m%error)
                rms=rms+m%sum_squares/max(1,m%checks)
            end do
            if(ticks<=0) error stop 'Insufficient timer resolution'
            times(i)=real(ticks,real64)/clock_rate/batch
            worst=max(worst,sample_error)
            if(len(csv)>0) then
                write(unit,'(a,3(",",i0),5(",",es24.16e3),",",l1)') metadata//','//size_name//','//name, &
                    i,batch,m%work, &
                    times(i),m%work/times(i),sample_error,sqrt(rms/batch),m%tolerance,sample_error<=m%tolerance
            end if
        end do
        do i=2,repeats
            t=times(i)
            k=i
            do while(k>1)
                if(times(k-1)<=t) exit
                times(k)=times(k-1)
                k=k-1
            end do
            times(k)=t
        end do
        median=(times((repeats+1)/2)+times(repeats/2+1))/2
        ! Nearest-rank ceil(0.95 * repeats), without rounding or multiplication overflow.
        p95_rank=repeats-repeats/20
        ok=worst<=m%tolerance
        failed=failed.or..not.ok
        write(*,'(a21,1x,i8,4f12.5,2es13.4,2x,a)') name,m%work,1000*median,1000*times(1), &
            1000*times(p95_rank),1000*times(repeats),m%work/median,worst,trim(merge('PASS','FAIL',ok))
        if(.not.ok) write(error_unit,'(2a,es12.4)') name,' exceeded tolerance ',m%tolerance
    end subroutine
end program
