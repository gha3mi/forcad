!> A single, project-specific Studio figure. All coordinates are typographic points.
program studio_plot
    use, intrinsic :: iso_fortran_env, only: i64=>int64
    use fplotlib, only: dp,axes,clf,rc,figure,add_axes,axis,xlim,ylim,text,add_rectangle,savefig,render_svg
    use fplotlib_text, only: text_width
    use fplotlib_glyphs, only: face_regular,face_bold,face_mono
    use studio_plot_cli, only: input_t,parse_cli,ensure_dir,fail
    use studio_plot_str, only: int_to_str,format_int_commas,setting_text,wrap_text,wrapped_lines_t
    use studio_plot_data, only: comparison_t,read_comparison,motions,stage_count,stage_names,settings_equal
    implicit none

    character(*),parameter :: sep='   ·   '
    character(*),parameter :: ink='#142637',muted='#465968',grid='#dce4e8',rule='#94aab6'
    character(*),parameter :: palette(*)=[character(7)::'#075d95','#c9520b','#7351a3','#007861', &
        '#ad3565','#886114','#356c77','#40416e','#416f27','#905663','#005569']
    character(*),parameter :: patterns(*)=[character(4)::'','///','|||','xxx','---','+++',repeat(achar(92),3),'//']
    character(*),parameter :: metric(*)=[character(16)::motions,'P50 frame time','P95 frame time','P99 frame time','Peak memory']
    real(dp),parameter :: margin=26,left=189,sheet_width=2400,sheet_height=3900
    integer,parameter :: speed=1,scaling=2,wall=3,workers=4
    type(input_t),allocatable :: inputs(:)
    type(comparison_t) :: report
    type(axes) :: page
    character(:),allocatable :: output,format,view,action
    character(156),allocatable :: names(:)
    integer,allocatable :: styles(:),thread_rows(:),all_rows(:),profile_rows(:)
    integer :: nb,nc,i,baseline,reference,columns,row_count
    logical :: drawing,memory
    real(dp) :: w,h,y,font_scale,extra

    call parse_cli(inputs,output,format,view,action)
    call read_comparison(inputs,view,action,report)
    nb=size(report%at,1)
    nc=size(report%at,2)
    allocate(names(nb),styles(nb))
    call identify_builds()
    all_rows=[(i,i=1,nc)]
    profile_rows=pack(all_rows,[(report%run(report%at(1,i))%profiled,i=1,nc)])
    memory=all([(report%run(i)%peak>0,i=1,nb*nc)])
    call find_scaling()
    ! One physical sheet (3200 x 5200 CSS pixels at 96 dpi) for every project.
    ! Reflow short comparisons vertically and fit dense ones without stretching text.
    columns=8
    if(nb*nc<=45)columns=4
    if(nb*nc<=12)columns=2
    if(nb*nc<=4)columns=1
    if(size(profile_rows)>0)columns=max(4,columns)
    w=max(800.0_dp,left+margin+155*min(columns,count(report%show)+3+merge(1,0,memory)))
    if(size(profile_rows)>0)w=max(w,left+margin+6*155)
    drawing=.false.
    extra=0
    call layout()
    w=max(w,(y+margin)*sheet_width/sheet_height)
    h=w*sheet_height/sheet_width
    font_scale=sheet_width/w
    call layout()
    extra=max(0.0_dp,(h-y-margin)/row_count)
    call clf()
    call rc(text_color=ink,fontsize=10.0_dp,facecolor='white',parse_math=.false.)
    call figure(figsize=[sheet_width,sheet_height]/72,dpi=96.0_dp)
    call axis('off')
    page=add_axes([0.0_dp,0.0_dp,1.0_dp,1.0_dp])
    call axis('off')
    call xlim(0.0_dp,w)
    call ylim(0.0_dp,h)
    drawing=.true.
    call layout()
    call ensure_dir(output)
    call save(format)

contains

    subroutine save(extension)
        character(*),intent(in) :: extension
        character(:),allocatable :: dest,svg
        integer :: unit,io
        dest=output//'/comparison.'//extension
        if(extension=='svg')then
            ! Inkscape assigns g<number> to unnamed groups on import. Avoid
            ! collisions with fplotlib's glyph paths and their references.
            svg=render_svg()
            call glyph_ids(svg,'<path id="g')
            call glyph_ids(svg,'xlink:href="#g')
            open(newunit=unit,file=dest,access='stream',form='unformatted',status='replace',action='write',iostat=io)
            if(io/=0)call fail('Cannot create '//dest)
            write(unit)svg
            close(unit)
        else
            call savefig(dest)
        end if
        print '(a)',dest
    end subroutine

    subroutine glyph_ids(svg,prefix)
        character(:),allocatable,intent(inout) :: svg
        character(*),intent(in) :: prefix
        integer :: start,k
        start=1
        do
            k=index(svg(start:),prefix)
            if(k==0)exit
            k=start+k+len(prefix)-2
            svg(k:k)='f'
            start=k+1
        end do
    end subroutine

    function num(n) result(s)
        integer,intent(in) :: n
        character(:),allocatable :: s
        s=trim(int_to_str(n))
    end function

    function amount(v) result(s)
        real(dp),intent(in) :: v
        character(:),allocatable :: s
        character(32) :: buf
        if(v==0.0_dp)then
            buf='0'
        else if(v>=10000.or.v<0.001_dp)then
            write(buf,'(es9.1e2)')v
        else if(v>=1000)then
            write(buf,'(i0)')nint(v)
        else if(v>=1)then
            write(buf,'(f8.1)')v
        else if(v>=0.1_dp)then
            write(buf,'(f8.2)')v
        else
            write(buf,'(f8.4)')v
        end if
        s=trim(adjustl(buf))
    end function

    subroutine identify_builds()
        integer :: b,m,k
        logical :: used(size(palette))
        used=.false.
        styles=0
        do b=1,nb
            associate(r=>report%run(report%at(b,1)))
                names(b)=r%name
                select case(r%name)
                case('GNU Fortran')
                    k=1
                case('Intel ifx')
                    k=2
                case('LLVM Flang')
                    k=3
                case('NVIDIA')
                    k=4
                case('LFortran')
                    k=5
                case default
                    cycle
                end select
                if(.not.used(k))styles(b)=k
                used(k)=.true.
            end associate
        end do
        do b=1,nb
            if(styles(b)==0)then
                k=findloc(used,.false.,dim=1)
                if(k==0)k=b
                styles(b)=k
                if(k<=size(used))used(k)=.true.
            end if
            do m=1,b-1
                if(names(m)/=names(b))cycle
                if(report%run(report%at(m,1))%version==report%run(report%at(b,1))%version)then
                    names(b)=trim(names(b))//' ('//num(b)//')'
                end if
            end do
        end do
    end subroutine

    subroutine find_scaling()
        integer :: c,n,t,j,ios
        integer :: requests(nc),indices(nc)
        n=0
        reference=1
        baseline=0
        do c=1,nc
            if(report%run(report%at(1,c))%id=='geometry')reference=c
        end do
        ! Only compare thread counts for the same workload. This also covers
        ! custom, individually collected runs without suite metadata.
        do c=1,nc
            associate(r=>report%run(report%at(1,c)),ref=>report%run(report%at(1,reference)))
                if(r%id/=ref%id.and.r%category/='OpenMP')cycle
                if(.not.settings_equal(r%settings,ref%settings,ignore_threads=.true.))cycle
                if(any(abs(r%scale-ref%scale)>1.0e-9_dp))cycle
                if(verify(trim(r%settings%omp_num_threads),'0123456789')/=0)cycle
                read(r%settings%omp_num_threads,*,iostat=ios)t
                if(ios/=0)cycle
                if(t<1.or.any(requests(:n)==t))cycle
                j=n+1
                do while(j>1)
                    if(requests(j-1)<t)exit
                    indices(j)=indices(j-1)
                    requests(j)=requests(j-1)
                    j=j-1
                end do
                indices(j)=c
                requests(j)=t
                if(t==1)baseline=c
                n=n+1
            end associate
        end do
        if(baseline==0.or.n<2)n=0
        thread_rows=indices(:n)
    end subroutine

    subroutine label(x,top,s,fs,color,bold,align,background,family)
        real(dp),intent(in) :: x,top,fs
        character(*),intent(in) :: s,color
        logical,intent(in),optional :: bold,background
        character(*),intent(in),optional :: align,family
        character(8) :: weight,ha
        if(.not.drawing)return
        weight='normal'
        ha='left'
        if(present(bold))then
            if(bold)weight='bold'
        end if
        if(present(align))ha=align
        if(present(background))then
            call text(x,h-top,trim(s),fontsize=fs*font_scale,color=color,va='center',ha=trim(ha),fontweight=trim(weight), &
                bbox_facecolor='white',bbox_edgecolor='none',bbox_pad=0.02_dp)
        else
            call text(x,h-top,trim(s),fontsize=fs*font_scale,color=color,va='center',ha=trim(ha),fontweight=trim(weight), &
                fontfamily=family)
        end if
    end subroutine

    subroutine box(x,top,width,height,color)
        real(dp),intent(in) :: x,top,width,height
        character(*),intent(in) :: color
        if(.not.drawing.or.width<=0.or.height<=0)return
        call add_rectangle([x,h-top-height],width,height,facecolor=color,edgecolor='none',lw=0.0_dp)
    end subroutine

    subroutine bar(b,x,cy,width,height)
        integer,intent(in) :: b
        real(dp),intent(in) :: x,cy,width,height
        integer :: col,pattern
        if(.not.drawing.or.width<=0)return
        col=1+mod(styles(b)-1,size(palette))
        pattern=1+mod(styles(b)-1,size(patterns))
        call add_rectangle([x,h-cy-height/2],width,height,facecolor=palette(col),edgecolor='white', &
            lw=0.0_dp,hatch=trim(patterns(pattern)))
    end subroutine

    subroutine layout()
        integer :: j

        row_count=0
        y=margin+6
        call label(margin,y,'ForCAD Studio v'//trim(report%run(1)%settings%studio_version),22.0_dp,ink,.true.)
        y=y+18
        call box(margin,y,w-2*margin,0.85_dp,ink)
        y=y+23
        do j=1,8,columns
            call section(speed,all_rows,j,j+columns-1)
        end do
        if(size(thread_rows)>0)call section(scaling,thread_rows)
        if(size(profile_rows)>0)then
            call section(wall,profile_rows)
            call section(workers,profile_rows)
        end if
        call benchmark_footer()
    end subroutine

    function counted(n,noun) result(s)
        integer,intent(in) :: n
        character(*),intent(in) :: noun
        character(:),allocatable :: s
        s=trim(format_int_commas(int(n,i64)))//' '//noun
        if(n/=1)s=s//'s'
    end function

    subroutine project_summary()
        real(dp) :: x,right,table,points,bottom,space,first
        integer :: j,n
        integer(i64) :: pts,quads
        character(:),allocatable :: info
        type(wrapped_lines_t) :: lines

        right=w-margin
        table=right-max(352.0_dp,0.44_dp*(right-margin))
        points=right-0.39_dp*(right-table)
        space=table-margin-24
        call label(margin,y,'Viewport benchmark',11.0_dp,ink,.true.)
        call label(table,y,'Reference workload',10.5_dp,ink,.true.)
        call label(points,y,'Projected points/frame',10.5_dp,ink,.true.,'right')
        call label(right,y,'Display quads/frame',10.5_dp,ink,.true.,'right')
        call box(margin,y+10,right-margin,0.55_dp,rule)
        first=y+24
        associate(s=>report%run(report%at(1,reference))%settings)
            y=first
            call wrap_text(report%project,int(space/8),lines)
            do j=1,lines%n
                call label(margin,y,lines%lines(j),11.0_dp,ink,.true.)
                if(j<lines%n)y=y+16
            end do
            info=''
            if(s%visible_curves>0)info=info//sep//counted(s%visible_curves,'curve')
            if(s%visible_surfaces>0)info=info//sep//counted(s%visible_surfaces,'surface')
            if(s%visible_volumes>0)info=info//sep//counted(s%visible_volumes,'volume')
            info=info//sep//num(s%width)//' × '//num(s%height)//' px'
            x=margin+text_width(trim(lines%lines(lines%n)),11.0_dp,face_bold)
            if(x+text_width(info,11.0_dp,face_regular)>margin+space)then
                y=y+17
                x=margin
                info=info(len(sep)+1:)
            end if
            call summary_line(x,table-24,info)
            y=y+18
            info=counted(nc,'configuration')//sep//counted(s%repeats,'repetition')//sep// &
                counted(report%frames,'frame')//'/configuration'
            call summary_line(margin,table-24,info)
            bottom=y

            ! These means describe only the reference run and selected gestures.
            y=first-18
            do j=1,2
                n=count(report%show(2*j-1:2*j))*s%repeats*s%frames_per_action*nb
                if(n==0)cycle
                pts=sum(report%run(report%at(:,reference))%points(j))
                quads=sum(report%run(report%at(:,reference))%quads(j))
                y=y+18
                call label(table,y,merge('Fit view     ','Close-up view',j==1),11.0_dp,muted)
                call label(points,y,format_int_commas(nint(real(pts,dp)/n,i64)),11.0_dp,ink,align='right')
                call label(right,y,format_int_commas(nint(real(quads,dp)/n,i64)),11.0_dp,ink,align='right')
            end do
        end associate
        y=max(bottom,y)
    end subroutine

    subroutine summary_line(x,right,info)
        real(dp),intent(in) :: x,right
        character(*),intent(in) :: info
        type(wrapped_lines_t) :: lines
        integer :: j

        if(text_width(info,11.0_dp,face_regular)<=right-x)then
            call label(x,y,info,11.0_dp,muted)
            return
        end if
        call wrap_text(info,int((right-x)/6.3_dp),lines)
        do j=1,lines%n
            if(j>1)y=y+15
            call label(x,y,lines%lines(j),11.0_dp,muted)
        end do
    end subroutine

    function span(values) result(s)
        integer,intent(in) :: values(2)
        character(:),allocatable :: s
        s=num(values(1))
        if(values(1)/=values(2))s=s//'–'//num(values(2))
    end function

    subroutine benchmark_footer()
        character(:),allocatable :: info,threads,caption

        call box(margin,y,w-2*margin,0.8_dp,ink)
        y=y+18
        call project_summary()
        y=y+18
        associate(r=>report%run(report%at(1,reference)),s=>report%run(report%at(1,reference))%settings)
            threads=trim(s%omp_num_threads)
            if(any(report%run(report%at(1,:))%settings%omp_num_threads/=threads))then
                threads='OpenMP sweep (reference OMP_NUM_THREADS='//threads//')'
            else if(threads=='runtime-default')then
                threads='OpenMP runtime default'
            else
                threads='OMP_NUM_THREADS='//threads
            end if
            caption=trim(r%label)
            if(len(caption)==0.and.nc>1)caption='First configuration'
            if(len(caption)>0)caption=caption//sep
            info=caption//setting_text(s%spacing)//' px spacing'//sep//setting_text(s%tolerance)//' px tolerance'// &
                sep//counted(s%samples_per_pixel,'sample')//'/pixel'
            if(s%adaptive==0)info=info//sep//'Adaptive off'
            call label(margin,y,'Reference settings',11.0_dp,ink,.true.)
            call summary_line(left,w-margin,info//sep//threads)
        end associate

        y=y+23
        call compiler_key()
        call box(margin,y+9,w-2*margin,0.55_dp,rule)
        y=y+23
        call benchmark_command()
        y=y+7
        if(report%run(1)%settings%repeats>1)call footnote('Whiskers show the minimum and maximum FPS across repetitions.')
        if(report%frames<100)call footnote('With fewer than 100 frames, P99 equals the maximum frame time.')
        if(size(profile_rows)>0)call footnote('Worker times can exceed wall time. Grid coverage and shading are part of the face total.')
        y=y+12
    end subroutine

    subroutine compiler_key()
        integer :: b,c
        real(dp) :: x,width
        character(:),allocatable :: version,info

        call label(margin,y,merge('Compiler ','Compilers',nb==1),11.0_dp,ink,.true.)
        x=left
        do b=1,nb
            version=trim(report%run(report%at(b,1))%version)
            width=37+text_width(trim(names(b)),11.0_dp,face_bold)
            if(x+width+6+text_width(version,11.0_dp,face_regular)>w-margin.and.x>left)then
                x=left
                y=y+19
            end if
            call bar(b,x,y,29.0_dp,10.0_dp)
            call label(x+37,y,trim(names(b)),11.0_dp,ink,.true.)
            x=x+width+6
            call label(x,y,version,11.0_dp,muted)
            x=x+text_width(version,11.0_dp,face_regular)+30
            do c=1,nc
                associate(r=>report%run(report%at(b,c)))
                    if(r%settings%target_fps<=0)cycle
                    info='Auto FPS '//setting_text(r%settings%target_fps)//sep//span(r%samples)//' samples/pixel'// &
                        sep//'Pixel step '//span(r%step)
                    if(x+text_width(info,10.0_dp,face_regular)>w-margin)then
                        y=y+15
                        x=left+37
                    end if
                    call label(x,y,info,10.0_dp,muted)
                    x=x+text_width(info,10.0_dp,face_regular)+30
                end associate
            end do
        end do
    end subroutine

    subroutine benchmark_command()
        character(*),parameter :: prefix='pixi run -e "$compiler" fpm run --features studio-benchmark,release '// &
            '--example studio_benchmark --'
        character(:),allocatable :: command,caption
        integer :: cut,limit

        ! Pixi runs outside the benchmark. Use a portable example, never the
        ! compiler's build paths or the child invocation of an individual case.
        command=prefix
        caption='Run example'
        associate(r=>report%run(report%at(1,reference)))
            if(allocated(r%arguments))then
                if(len(r%arguments)>0)command=command//' '//r%arguments
            else
                if(len_trim(r%id)>0)then
                    caption='Full suite example'
                    command=command//' --suite all'
                end if
                if(.not.r%present_view(1))command=command//' --case close'
                if(.not.r%present_view(2))command=command//' --case fit'
                if(r%settings%repeats/=merge(5,3,len_trim(r%id)>0))command=command//' --repeat '//num(r%settings%repeats)
            end if
        end associate
        command=command//' --project "$project"'
        call label(margin,y,caption,11.0_dp,ink,.true.)
        ! Wrap before options, or inside a long list without adding whitespace.
        limit=int((w-margin-left)/text_width('M',11.0_dp,face_mono))
        do while(len(command)>limit)
            cut=index(command(:limit+1),' --',back=.true.)
            if(cut==0)cut=index(command(:limit-1),',',back=.true.)
            if(cut==0)cut=limit-1
            call label(left,y,command(:cut)//achar(92),11.0_dp,ink,family='monospace')
            command=command(cut+1:)
            y=y+14
        end do
        call label(left,y,command,11.0_dp,ink,family='monospace')
    end subroutine

    subroutine footnote(s)
        character(*),intent(in) :: s
        y=y+15
        call label(margin,y,s,10.0_dp,muted)
    end subroutine

    subroutine section(kind,rows,first,final)
        integer,intent(in),optional :: first,final
        integer,intent(in) :: kind,rows(:)
        integer :: cols(stage_count),j,k,n,b,c,m,offset
        character(32) :: titles(stage_count),units(stage_count)
        character(:),allocatable :: heading,category,previous,s
        logical :: include(stage_count)
        real(dp) :: x,top,stride,length,extent(stage_count),last,cy,rh
        real(dp) :: v,lo,hi,xend,spacing,pitch,bar_height,last_key
        type(wrapped_lines_t) :: lines

        titles=''
        units=''
        include=.false.
        offset=0
        select case(kind)
        case(speed)
            heading='Configuration'
            titles(:8)=metric
            units(:4)='frames/s'
            units(5:7)='ms'
            units(8)='MiB'
            include(:8)=[report%show,.true.,.true.,.true.,memory]
            include(:first-1)=.false.
            include(final+1:)=.false.
            if(columns<8)then
                if(first<=4)then
                    heading='Navigation speed'
                else
                    heading='Frame time'
                    if(include(8))heading='Peak memory'
                    if(include(8).and.any(include(5:7)))heading='Frame time and memory'
                end if
            end if
        case(scaling)
            heading='OpenMP speedup'
            titles(:4)=motions
            units(:4)='relative to 1 thread'
            include(:4)=report%show
        case(wall,workers)
            if(kind==wall)then
                heading='Stage wall times'
            else
                heading='Worker totals'
                offset=6
            end if
            titles=stage_names
            units='mean ms/frame'
            do k=1+offset,6+offset
                include(k)=any(report%run(:nb*nc)%stage(k)>0).and.all(report%run(:nb*nc)%stage(k)>=0)
            end do
        case default
            return
        end select
        n=count(include)
        if(n==0)return
        cols(:n)=pack([(k,k=1,stage_count)],include)
        stride=(w-left-margin)/n
        length=stride-44
        row_count=row_count+size(rows)
        pitch=11+0.78_dp*extra/nb
        bar_height=0.69_dp*pitch
        spacing=max(22,nb*11+7)+extra
        extent=0
        do j=1,n
            k=cols(j)
            do c=1,size(rows)
                do b=1,nb
                    call measure(kind,rows(c),b,k,v,lo,hi)
                    extent(k)=max(extent(k),hi)
                end do
            end do
        end do
        if(kind==speed)then
            extent(:4)=maxval([(maxval(report%run(j)%high),j=1,nb*nc)])
            extent(5:7)=maxval([(maxval(report%run(j)%latency),j=1,nb*nc)])
        else if(kind==scaling)then
            extent(:4)=maxval(extent(:4))
        end if
        call label(margin,y,heading,12.0_dp,ink,.true.)
        if(kind==speed)then
            if(any(include(:4)))then
                call label(margin,y+15,'Higher FPS is better',9.5_dp,muted)
            else
                call label(margin,y+15,'Lower is better',9.5_dp,muted)
            end if
        else if(kind==scaling)then
            call label(margin,y+15,'Requested threads',9.5_dp,muted)
        else
            call label(margin,y+15,'Independent scales',9.5_dp,muted)
        end if
        top=y+38
        do j=1,n
            k=cols(j)
            x=left+(j-1)*stride
            call label(x+length/2,y,titles(k),11.2_dp,ink,.true.,'center')
            call label(x+length/2,y+15,units(k),9.5_dp,muted,align='center')
            extent(k)=axis_limit(extent(k))
        end do
        ! Determine the exact baseline of every row before placing the grid.
        last=top+4
        previous=''
        do m=1,2
            y=top+4
            last_key=top
            if(m==2.and.drawing)then
                do j=1,n
                    k=cols(j)
                    x=left+(j-1)*stride
                    call scale_axis(x,top,last,length,extent(k),size(rows)>10)
                end do
            end if
            previous=''
            do c=1,size(rows)
                call row_caption(kind,rows(c),category,s)
                if(category/=previous)then
                    y=y+15
                    if(m==2.and.drawing)then
                        call label(margin,y,category,11.0_dp,ink,.true.)
                        if(y-last_key>650.and.last-y>170)then
                            call box(left-1,y-7,w-margin-left+1,14.0_dp,'#ffffff')
                            do j=1,n
                                k=cols(j)
                                x=left+(j-1)*stride
                                call label(x+length/2,y,titles(k),9.2_dp,muted,.true.,'center')
                            end do
                            last_key=y
                        else
                            call box(left,y,w-margin-left,0.5_dp,rule)
                        end if
                    end if
                    previous=category
                    y=y+5
                end if
                call wrap_text(s,25,lines)
                rh=max(spacing,12.0_dp*lines%n+6)
                if(m==2.and.drawing)then
                    do j=1,lines%n
                        cy=y+rh/2+12*(j-0.5_dp*(1+lines%n))
                        call label(margin+7,cy,lines%lines(j),10.4_dp,ink)
                    end do
                    do j=1,n
                        k=cols(j)
                        x=left+(j-1)*stride
                        do b=1,nb
                            cy=y+rh/2+pitch*(b-0.5_dp*(nb+1))
                            call measure(kind,rows(c),b,k,v,lo,hi)
                            call bar(b,x,cy,length*v/extent(k),bar_height)
                            xend=x+length*hi/extent(k)
                            if(hi-lo>1.0e-8_dp)call whisker(x+length*lo/extent(k),xend,cy)
                            if(kind==scaling)then
                                s=ratio(v)
                            else
                                s=amount(v)
                            end if
                            call label(xend+3,cy,s,9.0_dp,ink,background=.true.)
                        end do
                    end do
                end if
                y=y+rh
            end do
            last=y+3
        end do
        y=last+merge(41,26,size(rows)>10)
    end subroutine

    subroutine measure(kind,c,b,k,v,lo,hi)
        integer,intent(in) :: kind,c,b,k
        real(dp),intent(out) :: v,lo,hi
        associate(r=>report%run(report%at(b,c)))
            select case(kind)
            case(scaling)
                v=r%fps(k)/report%run(report%at(b,baseline))%fps(k)
            case(wall,workers)
                v=r%stage(k)
            case default
                select case(k)
                case(1:4)
                    v=r%fps(k)
                    lo=r%low(k)
                    hi=r%high(k)
                    return
                case(5:7)
                    v=r%latency(k-4)
                case default
                    v=r%peak
                end select
            end select
        end associate
        lo=v
        hi=v
    end subroutine

    subroutine row_caption(kind,c,category,s)
        integer,intent(in) :: kind,c
        character(:),allocatable,intent(out) :: category,s
        associate(r=>report%run(report%at(1,c)),a=>report%run(report%at(1,c))%settings)
            category=trim(r%category)
            s=trim(r%label)
            if(kind==scaling)then
                category=''
                s=trim(a%omp_num_threads)
                return
            end if
            if(r%id=='geometry'.or.r%id=='render')s=s//' / '//num(a%samples_per_pixel)//' spp'
            if(len_trim(r%id)==0)then
                s=trim(adjustl(a%project(len(report%project)+1:)))
                if(len(s)==0)s='Geometry'
                if(a%mesh_visible==1.and.index(s,'[Meshes only]')==0)s=s//' + meshes'
                if(a%adaptive==0)s=s//' / adaptive off'
                if(a%target_fps>0)s=s//' / Auto FPS '//setting_text(a%target_fps)
                if(nc>1)then
                    s=s//' / '//num(a%samples_per_pixel)//' spp'
                    if(any(report%run(report%at(1,:))%settings%spacing/=a%spacing))s=s//' / spacing '//setting_text(a%spacing)//' px'
                    if(any(report%run(report%at(1,:))%settings%tolerance/=a%tolerance))s=s//' / tolerance '//setting_text(a%tolerance)//' px'
                    if(any(report%run(report%at(1,:))%settings%omp_num_threads/=a%omp_num_threads))s=s//' / threads '//trim(a%omp_num_threads)
                end if
            end if
        end associate
    end subroutine

    function ratio(v) result(s)
        real(dp),intent(in) :: v
        character(32) :: s
        write(s,'(f10.2,"x")')v
        s=adjustl(s)
    end function

    ! Three equal, zero-based intervals. All motion columns share a scale,
    ! as do the three percentiles, even when only one view is requested.
    real(dp) function axis_limit(high)
        real(dp),intent(in) :: high
        real(dp),parameter :: steps(*)=[1.0_dp,1.2_dp,1.5_dp,2.0_dp,2.5_dp,3.0_dp,4.0_dp,5.0_dp,6.0_dp,8.0_dp,10.0_dp]
        real(dp) :: unit
        unit=10.0_dp**floor(log10(max(1.0e-12_dp,high)/3))
        axis_limit=3*unit*minval(steps,mask=3*unit*steps>=high*(1.0_dp-1.0e-12_dp))
    end function

    subroutine scale_axis(x,top,bottom,length,limit,repeat_ticks)
        real(dp),intent(in) :: x,top,bottom,length,limit
        logical,intent(in) :: repeat_ticks
        real(dp) :: pos
        character(:),allocatable :: tick
        integer :: j,intervals
        intervals=3
        if(limit<0.03_dp.or.limit>3000)intervals=2
        do j=0,intervals
            pos=x+length*j/intervals
            tick=setting_text(limit*j/intervals)
            if(len(tick)>6)tick=amount(limit*j/intervals)
            call box(pos,top,0.5_dp,bottom-top,merge(rule,grid,j==0))
            call label(pos,top-7,tick,8.8_dp,muted,align='center')
            if(repeat_ticks)call label(pos,bottom+9,tick,8.8_dp,muted,align='center')
        end do
        call box(x,top,length,0.6_dp,ink)
        call box(x,bottom,length,0.6_dp,ink)
    end subroutine

    subroutine whisker(a,b,cy)
        real(dp),intent(in) :: a,b,cy
        integer :: j
        real(dp) :: size
        character(7) :: colour
        do j=1,2
            size=merge(1.8_dp,0.8_dp,j==1)
            colour=merge('#ffffff',ink,j==1)
            call box(a,cy-size/2,b-a,size,colour)
            call box(a-size/2,cy-2.5_dp,size,5.0_dp,colour)
            call box(b-size/2,cy-2.5_dp,size,5.0_dp,colour)
        end do
    end subroutine
end program studio_plot
