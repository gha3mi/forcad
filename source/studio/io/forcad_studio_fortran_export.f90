module forcad_studio_fortran_export
    use, intrinsic :: iso_c_binding, only: c_int,c_null_char
    use qt, only: QDir_removeRecursively
    use forcad_studio_document, only: studio_document_t
    use forcad_core, only: rk, feature
    use forcad_studio_core_codec, only: native_patch_data, collect_native_patch_data
    use forcad_studio_core_assembly, only: multipatch_side_label
    use forcad_studio_fortran_text, only: source_writer,integer_list,logical_literal,quoted,real_literal
    use forcad_studio_dimensions, only: studio_design_t
    use forcad_studio_units, only: model_units
    use forcad_studio_mesh, only: mesh_rule_t
    use forcad_studio_project_mesh, only: mesh_design_roots
    use forcad_studio_fortran_mesh, only: write_mesh_calls,write_mesh_routines
    use forcad_studio_multipatch, only: multipatch_draft
    use forcad_studio_patch_groups, only: count_multipatches
    use forcad_studio_platform_files, only: temporary_private_directory,create_private_file,current_directory,close_file, &
        replace_file,last_path_separator
    use forcad_studio_labels, only: integer_text
    use forcad_studio_scene, only: project_patch_exists
    implicit none(type,external)
    private
    public :: export_project_fortran

    character(7),parameter :: ranks(3)=[character(7)::'curve','surface','volume']
    character(8),parameter :: patch_names(3)=[character(8)::'curves','surfaces','volumes']
    character(1),parameter :: directions(3)=['u','v','w']

contains

    subroutine export_project_fortran(document,path,error)
        type(studio_document_t),intent(in) :: document
        character(*),intent(in) :: path
        character(:),allocatable,intent(out) :: error
        type(source_writer) :: source
        character(:),allocatable :: parent,staging,temporary
        integer :: separator,io,closed
        integer(c_int) :: file
        logical :: removed

        error='Could not prepare the Fortran export destination.'
        if(len_trim(path)==0.or.index(path,c_null_char)>0)return
        separator=last_path_separator(path)
        parent='.'
        if(separator>0)parent=path(:separator)
        staging=temporary_private_directory(parent,'.forcad-source.')
        if(len(staging)==0)return
        temporary=staging//'/project.f90'
        file=create_private_file(current_directory,temporary)
        if(file>=0)then
            if(close_file(file)==0)then
                open(newunit=source%unit,file=temporary,access='stream',form='unformatted', &
                    status='old',action='write',iostat=io)
                if(io==0)then
                    call write_project(source,document,error)
                    close(source%unit,iostat=closed)
                    if(len(error)==0)then
                        error='Could not write the Fortran source.'
                        if(closed==0.and.source%complete(temporary))then
                            error='Could not replace the destination Fortran file.'
                            if(replace_file(temporary,path)==0)error=''
                        end if
                    end if
                end if
            end if
        end if
        removed=QDir_removeRecursively(staging)
    end subroutine export_project_fortran

    subroutine write_project(source,document,error)
        type(source_writer),intent(inout) :: source
        type(studio_document_t),intent(in) :: document
        character(:),allocatable,intent(out) :: error
        logical,allocatable :: include(:,:),current(:)
        type(mesh_rule_t),allocatable :: rules(:)
        integer :: geometry_outputs
        logical :: grouped(3)
        integer,allocatable :: roots(:),ids(:)
        type(feature) :: info
        class(*),allocatable :: geometry
        type(native_patch_data) :: data
        integer :: counts(3),kind,patch,assembly,assemblies,joins,mesh,part

        counts=[(document%patches%patch_count(kind),kind=1,3)]
        allocate(include(maxval(counts),3),source=.false.)
        do kind=1,3
            do patch=1,counts(kind)
                include(patch,kind)=project_patch_exists(document%show_templates,kind,patch,document%patches)
            end do
        end do
        assemblies=count_multipatches(document%multipatches)
        joins=0
        grouped=.false.
        do assembly=1,assemblies
            associate(group=>document%multipatches%groups(assembly))
                error='Multipatch '//integer_text(assembly)//' must be valid before exporting Fortran.'
                if(.not.group%validation%valid)return
                kind=group%definition%kind
                if(kind<1.or.kind>3.or..not.allocated(group%definition%members))return
                grouped(kind)=.true.
                do part=1,size(group%definition%members)
                    patch=group%definition%members(part)
                    if(.not.document%patches%patch_available(kind,patch))return
                    include(patch,kind)=.true.
                end do
                if(allocated(group%definition%joins))joins=joins+size(group%definition%joins)
            end associate
        end do
        allocate(current(document%mesh_count()),rules(document%mesh_count()))
        do mesh=1,document%mesh_count()
            current(mesh)=document%mesh_valid(mesh)
            if(.not.current(mesh))cycle
            associate(item=>document%meshes(mesh))
                do part=1,size(item%parts)
                    include(item%parts(part)%variant,item%kind)=.true.
                end do
            end associate
        end do

        ! Emit the same reachable definitions as Save. Slots handled by the
        ! design are removed from the list of literal NURBS constructors.
        call document%patches%live_outputs(roots)
        geometry_outputs=size(roots)
        call mesh_design_roots(document%meshes,document%patches,document%model_unit,roots,error,rules=rules,current=current)
        if(len(error)>0)return
        if(size(roots)>0)then
            call document%patches%design%model%branch_ids(roots,ids,source%status)
            if(source%status/=0)then
                error='Could not collect the project design inputs.'
                return
            end if
        end if
        error=''
        call source%line('program rebuild_forcad_project')
        call source%line('    use forcad_core, only: rk, curve, surface, volume, &')
        call source%line('        multipatch_curve, multipatch_surface, multipatch_volume')
        if(size(roots)>0)call source%line('    use forcad_core, only: model')
        if(geometry_outputs>0)call source%line('    use forcad_core, only: frame_t => frame, world_frame')
        if(document%mesh_count()>0)call source%line('    use forcad_core, only: topology, mesh, diagnostic')
        call source%line('    implicit none')
        if(size(roots)>0)call source%line('    type(model) :: design')
        call source%line('')
        do kind=1,3
            if(.not.any(include(:,kind)))cycle
            call source%line('    type('//trim(ranks(kind))//') :: '//trim(patch_names(kind))//'('//integer_text(counts(kind))//')')
            if(.not.grouped(kind))cycle
            call source%line('    type(multipatch_'//trim(ranks(kind))//') :: '//trim(ranks(kind))// &
                '_assemblies('//integer_text(assemblies)//')')
        end do
        call source%line('')
        call source%line('    call build_patches()')
        call source%line('    call build_assemblies()')
        call write_mesh_calls(source,document)
        call source%line("    print '(a)', 'Rebuilt "//integer_text(count(include))//' patches, '//integer_text(assemblies)// &
            ' multipatches, '//integer_text(joins)//' joins and '//integer_text(document%mesh_count())//" meshes.'")
        call source%line('')
        call source%line('contains')
        call source%line('')
        if(size(roots)>0)then
            associate(d=>document%patches%design)
                call write_design_routine(source,d,ids,roots(:geometry_outputs),include,error)
                if(len(error)>0)return
                do part=1,size(ids)
                    if(.not.d%links(ids(part))%frozen)cycle
                    call d%model%feature(ids(part),info,geometry)
                    error='Could not export a fixed design input.'
                    if(.not.allocated(geometry))return
                    if(.not.collect_native_patch_data(geometry,data))return
                    call write_patch_routine(source,info%rank(),ids(part),data,'fixed_input_')
                    error=''
                end do
            end associate
        end if
        call source%line('    subroutine build_patches()')
        if(size(roots)>0)call source%line('        call build_design()')
        do kind=1,3
            do patch=1,counts(kind)
                if(include(patch,kind))call source%line('        call '//patch_routine(kind,patch)//'('//patch_expression(kind,patch)//')')
            end do
        end do
        call source%line('    end subroutine build_patches')
        call source%line('')
        call source%line('    subroutine build_assemblies()')
        do assembly=1,assemblies
            call source%line('        call build_assembly_'//integer_text(assembly)//'()')
        end do
        call source%line('    end subroutine build_assemblies')
        call source%line('')

        do kind=1,3
            do patch=1,counts(kind)
                if(source%status/=0)return
                if(.not.include(patch,kind))cycle
                call document%patches%copy_geometry(kind,patch,geometry)
                error='Could not read '//trim(ranks(kind))//' '//integer_text(patch)//' for Fortran export.'
                if(.not.allocated(geometry))return
                if(.not.collect_native_patch_data(geometry,data))return
                call write_patch_routine(source,kind,patch,data)
                error=''
            end do
        end do
        do assembly=1,assemblies
            call write_assembly_routine(source,assembly,document%multipatches%groups(assembly)%definition)
        end do
        call write_mesh_routines(source,document,rules,current)
        call source%line('end program rebuild_forcad_project')
    end subroutine write_project

    subroutine write_design_routine(source,d,ids,roots,include,error)
        type(source_writer),intent(inout) :: source
        class(studio_design_t),intent(in) :: d
        integer,intent(in) :: ids(:),roots(:)
        logical,intent(inout) :: include(:,:)
        character(:),allocatable,intent(out) :: error
        type(feature) :: info
        integer :: i,id,n,width,span,kind
        character(:),allocatable :: key

        error=''
        n=0
        width=1
        span=128
        do i=1,size(ids)
            id=ids(i)
            if(d%links(id)%kind/=0)cycle
            call d%model%feature(id,info)
            n=n+1
            width=max(width,len(d%model%name(id)))
            span=max(span,len(info%input_expression(1)))
        end do

        call source%line('    subroutine build_design()')
        if(any(d%links(ids)%pattern))then
            call source%line('        use forcad_core, only: pattern, linear_pattern, circular_pattern, pattern_step, pattern_extent')
        end if
        if(size(roots)>0)call source%line('        type(frame_t) :: frame')
        do kind=1,3
            if(any(d%links(ids)%frozen.and.d%links(ids)%kind==kind))then
                call source%line('        type('//trim(ranks(kind))//') :: fixed_'//trim(ranks(kind)))
            end if
        end do
        if(n>0)then
            call source%line('        character('//integer_text(width)//') :: names('//integer_text(n)//')')
            call source%line('        character('//integer_text(span)//') :: formulas('//integer_text(n)//')')
        end if
        call source%line('')
        call source%statement('call design%set_length_unit('//quoted(model_units(d%unit))//')')
        if(n>0)then
            call source%line('        ! Edit the driving values here. Resolve all references together.')
            n=0
            do i=1,size(ids)
                id=ids(i)
                if(d%links(id)%kind/=0)cycle
                call d%model%feature(id,info)
                n=n+1
                key='('//integer_text(n)//') = '
                call source%statement('names'//key//quoted(d%model%name(id)))
                call source%statement('formulas'//key//quoted(info%input_expression(1)))
            end do
            call source%line('        call design%set_parameter(names, formulas)')
            call source%line('        if (.not. design%err%ok) error stop design%message()')
        end if
        do i=1,size(ids)
            id=ids(i)
            if(d%links(id)%kind==0)cycle
            call write_feature(source,d,id,error)
            if(len(error)>0)return
        end do
        call source%line('')
        do i=1,size(roots)
            id=roots(i)
            associate(link=>d%links(id))
                kind=link%kind
                if(.not.include(link%variant,kind))cycle
                call source%statement('call design%'//trim(ranks(kind))//'('//quoted(d%model%name(id))//', '// &
                    patch_expression(kind,link%variant)//')')
                include(link%variant,kind)=.false.
            end associate
        end do
        call source%line('        if (.not. design%err%ok) error stop design%message()')
        call source%line('    end subroutine build_design')
        call source%line('')
    end subroutine

    subroutine write_feature(source,d,id,error)
        use forcad_core, only: linear_pattern, pattern_step, sketch_constraint
        type(source_writer),intent(inout) :: source
        class(studio_design_t),intent(in) :: d
        integer,intent(in) :: id
        character(:),allocatable,intent(out) :: error
        type(feature) :: info
        character(:),allocatable :: op,args,key,profile,fixed
        integer,allocatable :: operands(:)
        type(sketch_constraint),allocatable :: rules(:)
        integer :: i,n,dim,width
        logical :: closed

        error=''
        call d%model%feature(id,info)
        call source%line('')
        key=quoted(d%model%name(id))
        if(info%source()==0)then
            call source%line('        frame = world_frame')
            associate(f=>info%placement())
                if(any(f%origin/=0))call source%reals('frame%origin',f%origin)
                do i=1,3
                    if(f%axes(i,i)==1.and.count(f%axes(:,i)/=0)==1)cycle
                    call source%statement('frame%axes(:, '//integer_text(i)//') = ['//real_literal(f%axes(1,i))//', '// &
                        real_literal(f%axes(2,i))//', '//real_literal(f%axes(3,i))//']')
                end do
            end associate
        else
            profile=quoted(d%model%name(info%source()))
        end if

        args=''
        if(info%is_detached())then
            fixed='fixed_'//trim(ranks(info%rank()))
            call source%statement('call fixed_input_'//integer_text(id)//'('//fixed//')')
            op='add_snapshot'
            args=', '//fixed
        else
            op=info%operation()
            select case(op)
            case('frame')
                op='set_frame'
            case('rectangle','circle','box','arc','cylinder','tube')
            case('line')
                args=', '//vector(1)//', '//vector(4)
            case('sketch','polyline')
                call source%line('        block')
                if(op=='sketch')then
                    call info%sketch_data(dim,closed,rules)
                    n=info%selector()
                    call source%line('        use forcad_core, only: sketch_constraint')
                    call source%line('        type(sketch_constraint) :: rules('//integer_text(size(rules))//')')
                else
                    dim=3
                    n=info%input_count()/dim
                end if
                width=expression_width(1,n*dim)
                if(width>0)then
                    call source%line('        character('//integer_text(width)//') :: points('//integer_list([n,dim])//')')
                else
                    call source%line('        real(rk) :: points('//integer_list([n,dim])//')')
                end if
                do i=1,n
                    call source%statement('points('//integer_text(i)//',:) = '//vector(1+(i-1)*dim,dim,width))
                end do
                args=', points'
                if(op=='sketch')then
                    do i=1,size(rules)
                        associate(rule=>rules(i))
                            call source%statement('rules('//integer_text(i)//') = sketch_constraint('//quoted(rule%kind)//', '// &
                                integer_list([rule%a,rule%b,rule%c,rule%d,rule%driver])//')')
                        end associate
                    end do
                    args=args//', rules'
                    if(info%input_count()>n*dim)args=args//', '//vector(n*dim+1,info%input_count()-n*dim)
                    args=args//', closed='//logical_literal(closed)
                end if
            case('sketch_edge')
                args=', '//profile//', '//integer_text(info%selector())
            case('end_face')
                args=', '//profile
            case('boundary')
                args=', '//profile//', '//quoted(multipatch_side_label(info%rank()+1,info%side()))
            case('extrude')
                args=', '//profile//', '//input(1)
                if(info%input_count()==4)args=args//', direction='//vector(2)
            case('sweep')
                operands=info%sources()
                args=', '//profile//', '//quoted(d%model%name(operands(2)))//', transport='//integer_text(info%transport())
                if(info%input_count()>0)args=args//', tolerance='//input(1)
            case('loft','fill')
                operands=info%sources()
                width=0
                do i=1,size(operands)
                    width=max(width,len(d%model%name(operands(i))))
                end do
                args=', [character('//integer_text(width)//') :: '//profile
                do i=2,size(operands)
                    args=args//', '//quoted(d%model%name(operands(i)))
                end do
                args=args//'], match='//logical_literal(info%matches())
                if(op=='loft')args=args//', degree='//input(1)
                if(op=='fill')args=args//', orient='//logical_literal(info%orients())
            case('fillet','chamfer','weight')
                args=', '//profile//', '//integer_text(info%selector())//', '//input(1)
                if(info%input_count()>1)args=args//', '//input(2)
            case('move_control')
                args=', '//profile//', '//integer_text(info%selector())//', '//vector(1)
            case('scale','mirror')
                args=', '//profile//', '//vector(1)//', '//vector(4)
            case('affine')
                args=', '//profile//', reshape('//vector(1,9)//', [3,3]), '//vector(10)//', '//vector(13)
            case('refine','insert_knot','extract','section','split')
                args=', '//profile//', '//integer_text(info%direction())//', '//input(1)
                if(info%input_count()>1)args=args//', '//input(2)
                if(op=='split')args=args//', '//quoted(merge('left ','right',info%side()==1))
            case('revolve','rotate')
                args=', '//profile//', '//vector(1)//', '//input(4)//', '//vector(5)
            case('pattern')
                associate(p=>info%pattern())
                    args=', '//profile//', pattern(mode='//trim(merge('linear_pattern  ','circular_pattern',p%mode==linear_pattern))// &
                        ', copies='//integer_text(p%copies)//', spacing='//trim(merge('pattern_step  ','pattern_extent',p%spacing==pattern_step))// &
                        '), direction='//vector(2)//', angle='//input(5)//', origin='//vector(6)
                end associate
            case('instance')
                args=', '//profile//', '//integer_text(info%selector())
            case('deform')
                args=', '//profile//', '//integer_text(info%selector())//', '//vector(5)//', counts=int('//vector(1)// &
                    '), row=int('//input(4)//')'
                if(info%input_count()==8)args=args//', handle_weight='//input(8)
            case('move')
                args=', '//profile//', '//vector(1)
            case default
                error='Unsupported design operation for '//d%model%name(id)
                return
            end select
            if(len(args)==0)then
                do i=1,info%input_count()
                    args=args//', '//input(i)
                end do
            end if
        end if
        if(info%source()==0)then
            if(op/='sketch'.or.info%frame_id()==0)args=args//', frame=frame'
        end if
        if(info%frame_id()>0)args=args//', frame_name='//quoted(d%model%name(info%frame_id()))
        call source%statement('call design%'//op//'('//key//args//')')
        if(op=='sketch'.or.op=='polyline')call source%line('        end block')
        call source%line('        if (.not. design%err%ok) error stop design%message()')

    contains
        function input(j) result(text)
            integer,intent(in) :: j
            character(:),allocatable :: text
            if(info%has_expression(j))then
                text=quoted(info%input_expression(j))
            else
                text=real_literal(info%input_value(j))
            end if
        end function

        integer function expression_width(first,count) result(length)
            integer,intent(in) :: first,count
            integer :: j
            length=0
            do j=first,first+count-1
                if(info%has_expression(j))length=max(64,length,len(info%input_expression(j)))
            end do
        end function

        function vector(first,count,field_width) result(text)
            integer,intent(in) :: first
            integer,optional,intent(in) :: count,field_width
            character(:),allocatable :: text
            character(64) :: number
            integer :: j,length,items

            items=3
            if(present(count))items=count
            if(present(field_width))then
                length=field_width
            else
                length=expression_width(first,items)
            end if
            text='['
            if(length>0)text=text//'character('//integer_text(length)//') :: '
            do j=first,first+items-1
                if(j/=first)text=text//', '
                if(length==0.or.info%has_expression(j))then
                    text=text//input(j)
                else
                    write(number,'(g0)')info%input_value(j)
                    text=text//quoted(number)
                end if
            end do
            text=text//']'
        end function
    end subroutine

    subroutine write_patch_routine(source,kind,patch,data,prefix)
        character(*),optional,intent(in) :: prefix
        type(source_writer),intent(inout) :: source
        integer,intent(in) :: kind,patch
        type(native_patch_data),intent(in) :: data
        character(:),allocatable :: routine,knots,weights,degree,wrap
        integer :: axis,points

        routine=patch_routine(kind,patch)
        if(present(prefix))routine=prefix//integer_text(patch)
        points=size(data%points,1)
        call source%line('    subroutine '//routine//'(patch)')
        call source%line('        type('//trim(ranks(kind))//'), intent(out) :: patch')
        do axis=1,kind
            call source%line('        real(rk) :: knots_'//directions(axis)//'('//integer_text(size(data%axes(axis)%knots))//')')
        end do
        call source%line('        real(rk) :: controls('//integer_text(size(data%points))//')')
        weights=''
        if(allocated(data%weights))then
            if(size(data%weights)>0)then
                call source%line('        real(rk) :: weights('//integer_text(size(data%weights))//')')
                weights=', weights=weights'
            end if
        end if
        call source%line('')
        do axis=1,kind
            call source%reals('knots_'//directions(axis),data%axes(axis)%knots)
        end do
        call source%reals('controls',reshape(data%points,[size(data%points)]))
        if(len(weights)>0)call source%reals('weights',data%weights)
        degree=integer_text(data%degree(1))
        wrap=logical_literal(data%wrap(1))
        knots='knots_u=knots_u'
        if(kind>1)then
            knots='knots_u=knots_u, knots_v=knots_v'
            if(kind==3)knots=knots//', knots_w=knots_w'
            degree='['//integer_list(data%degree(:kind))//']'
            do axis=2,kind
                wrap=wrap//', '//logical_literal(data%wrap(axis))
            end do
            wrap='['//wrap//']'
        end if
        call source%line('        call patch%define('//knots//', &')
        call source%line('            points=reshape(controls, ['//integer_text(points)//', '// &
            integer_text(size(data%points,2))//'])'//weights//', &')
        call source%line('            degree='//degree//', wrap_parameters='//wrap//')')
        call source%line("        if (.not. patch%err%ok) error stop 'ForCAD rejected "//trim(ranks(kind))//' '//integer_text(patch)//".'")
        call source%line('    end subroutine '//routine)
        call source%line('')
    end subroutine write_patch_routine

    subroutine write_assembly_routine(source,id,definition)
        type(source_writer),intent(inout) :: source
        integer,intent(in) :: id
        type(multipatch_draft),intent(in) :: definition
        character(:),allocatable :: group,routine,arguments,checks
        integer :: kind,i,a,b,join_count

        kind=definition%kind
        join_count=0
        if(allocated(definition%joins))join_count=size(definition%joins)
        group=trim(ranks(kind))//'_assemblies('//integer_text(id)//')'
        routine='build_assembly_'//integer_text(id)
        call source%line('    subroutine '//routine//'()')
        if(allocated(definition%joins))then
            do i=1,size(definition%joins)
                if(.not.allocated(definition%joins(i)%reparameterization))cycle
                call source%line('        real(rk), allocatable :: jet(:)')
                exit
            end do
        end if
        call source%line('        associate(group => '//group//')')
        do i=1,size(definition%members)
            call source%line('        call group%add_patch('//patch_expression(kind,definition%members(i))//')')
        end do
        checks='        if (.not. group%err%ok) error stop '
        call source%line(checks//"'Could not add patches to multipatch "//integer_text(id)//".'")
        call source%line('        if (group%patch_count() /= '//integer_text(size(definition%members))//') &')
        call source%line("            error stop 'Unexpected patch count in multipatch "//integer_text(id)//".'")
        if(allocated(definition%joins))then
            do i=1,size(definition%joins)
                associate(join=>definition%joins(i))
                    a=findloc(definition%members,join%patch_a,dim=1)
                    b=findloc(definition%members,join%patch_b,dim=1)
                    arguments=integer_text(a)//", '"//multipatch_side_label(kind,join%side_a)//"', "// &
                        integer_text(b)//", '"//multipatch_side_label(kind,join%side_b)//"', "//integer_text(join%continuity)
                    if(allocated(join%reparameterization))then
                        call source%line('        allocate(jet('//integer_text(size(join%reparameterization))//'))')
                        call source%reals('jet',real(join%reparameterization,rk))
                    end if
                    call source%line('        call group%connect('//arguments//', &')
                    arguments='            reverse='//logical_literal(join%reverse)//', geometric='//logical_literal(join%geometric)
                    if(kind==3)then
                        call source%line(arguments//', &')
                        arguments='            swap='//logical_literal(join%swap)//', flip=['// &
                            logical_literal(join%flip(1))//', '//logical_literal(join%flip(2))//']'
                    end if
                    if(allocated(join%reparameterization))arguments=arguments//', reparameterization=jet'
                    call source%line(arguments//')')
                    if(allocated(join%reparameterization))call source%line('        deallocate(jet)')
                end associate
            end do
        end if
        call source%line(checks//"'Could not reconnect multipatch "//integer_text(id)//".'")
        call source%line('        if (group%connection_count() /= '//integer_text(join_count)//') &')
        call source%line("            error stop 'Unexpected join count in multipatch "//integer_text(id)//".'")
        call source%line('        end associate')
        call source%line('    end subroutine '//routine)
        call source%line('')
    end subroutine write_assembly_routine

    function patch_routine(kind,patch) result(name)
        integer,intent(in) :: kind,patch
        character(:),allocatable :: name

        name='build_'//trim(ranks(kind))//'_'//integer_text(patch)
    end function patch_routine

    function patch_expression(kind,patch) result(expression)
        integer,intent(in) :: kind,patch
        character(:),allocatable :: expression

        expression=trim(patch_names(kind))//'('//integer_text(patch)//')'
    end function patch_expression

end module forcad_studio_fortran_export
