module studio_fortran_export
    use, intrinsic :: iso_c_binding, only: c_int,c_null_char
    use qt, only: QDir_removeRecursively
    use studio_document, only: studio_document_t,document_mesh_count,document_mesh_valid
    use studio_forcad, only: rk,native_patch_data,collect_native_patch_data,multipatch_side_label
    use studio_fortran_export_text, only: source_writer,integer_list,logical_literal,quoted,real_literal
    use studio_dimensions, only: studio_design_t
    use studio_units, only: model_units
    use forcad, only: design_definition
    use studio_fortran_export_mesh, only: write_mesh_calls,write_mesh_routines
    use studio_multipatch, only: multipatch_draft
    use studio_multipatch_collection, only: count_multipatches
    use studio_platform_files, only: temporary_private_directory,create_private_file,current_directory,close_file, &
        replace_file,last_path_separator
    use studio_presentation_text, only: integer_text
    use studio_scene, only: project_patch_exists
    use studio_single_patch, only: single_patch_count,single_patch_available,copy_single_patch_geometry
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
                open(newunit=source%unit,file=temporary,form='formatted',status='old',action='write',iostat=io)
                if(io==0)then
                    call write_project(source,document,error)
                    close(source%unit,iostat=closed)
                    if(len(error)==0)then
                        error='Could not write the Fortran source.'
                        if(source%status==0.and.closed==0)then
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
        logical,allocatable :: include(:,:)
        logical :: grouped(3)
        integer,allocatable :: roots(:),ids(:)
        type(design_definition) :: info
        class(*),allocatable :: geometry
        type(native_patch_data) :: data
        integer :: counts(3),kind,patch,assembly,assemblies,joins,mesh,part

        counts=[(single_patch_count(kind,catalog=document%patches),kind=1,3)]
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
                    if(.not.single_patch_available(kind,patch,document%patches))return
                    include(patch,kind)=.true.
                end do
                if(allocated(group%definition%joins))joins=joins+size(group%definition%joins)
            end associate
        end do
        do mesh=1,document_mesh_count(document)
            if(.not.document_mesh_valid(document,mesh))cycle
            associate(item=>document%meshes(mesh))
                do part=1,size(item%parts)
                    include(item%parts(part)%variant,item%kind)=.true.
                end do
            end associate
        end do

        ! Emit the same reachable definitions as Save. Slots handled by the
        ! design are removed from the list of literal NURBS constructors.
        call document%patches%live_outputs(roots)
        if(size(roots)>0)then
            call document%patches%design%model%branch_ids(roots,ids,source%status)
            if(source%status/=0)then
                error='Could not collect the project design inputs.'
                return
            end if
        end if
        error=''
        call source%line('program rebuild_forcad_project')
        call source%line('    use forcad, only: rk, nurbs_curve, nurbs_surface, nurbs_volume, &')
        call source%line('        nurbs_multipatch_curve, nurbs_multipatch_surface, nurbs_multipatch_volume')
        if(size(roots)>0)call source%line('    use forcad, only: parametric_model, coordinate_frame, world_frame')
        if(document_mesh_count(document)>0)call source%line('    use forcad_utils, only: export_vtk_legacy')
        call source%line('    implicit none')
        call source%line('')
        do kind=1,3
            if(.not.any(include(:,kind)))cycle
            call source%line('    type(nurbs_'//trim(ranks(kind))//') :: '//trim(patch_names(kind))//'('//integer_text(counts(kind))//')')
            if(.not.grouped(kind))cycle
            call source%line('    type(nurbs_multipatch_'//trim(ranks(kind))//') :: '//trim(ranks(kind))// &
                '_assemblies('//integer_text(assemblies)//')')
        end do
        call source%line('')
        call source%line('    call build_patches()')
        call source%line('    call build_assemblies()')
        call write_mesh_calls(source,document)
        call source%line("    print '(a)', 'Rebuilt "//integer_text(count(include))//' patches, '//integer_text(assemblies)// &
            ' multipatches, '//integer_text(joins)//' joins and '//integer_text(document_mesh_count(document))//" meshes.'")
        call source%line('')
        call source%line('contains')
        call source%line('')
        if(size(roots)>0)then
            associate(d=>document%patches%design)
                call write_design_routine(source,d,ids,roots,include,error)
                if(len(error)>0)return
                do part=1,size(ids)
                    if(.not.d%links(ids(part))%frozen)cycle
                    call d%model%get_definition(ids(part),info,geometry)
                    error='Could not export a fixed design input.'
                    if(.not.allocated(geometry))return
                    if(.not.collect_native_patch_data(geometry,data))return
                    call write_patch_routine(source,info%rank,ids(part),data,'fixed_input_')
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
                call copy_single_patch_geometry(kind,patch,geometry,catalog=document%patches)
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
        call write_mesh_routines(source,document)
        call source%line('end program rebuild_forcad_project')
    end subroutine write_project

    subroutine write_design_routine(source,d,ids,roots,include,error)
        type(source_writer),intent(inout) :: source
        class(studio_design_t),intent(in) :: d
        integer,intent(in) :: ids(:),roots(:)
        logical,intent(inout) :: include(:,:)
        character(:),allocatable,intent(out) :: error
        type(design_definition) :: info
        integer :: i,id,n,width,span,kind
        character(:),allocatable :: key

        error=''
        n=0
        width=1
        span=128
        do i=1,size(ids)
            id=ids(i)
            if(d%links(id)%kind/=0)cycle
            call d%model%get_definition(id,info)
            n=n+1
            width=max(width,len(d%model%name(id)))
            span=max(span,len(info%inputs(1)%text))
        end do

        call source%line('    subroutine build_design()')
        if(any(d%links(ids)%pattern))then
            call source%line('        use forcad, only: geometry_pattern, linear_pattern, circular_pattern, pattern_step, pattern_extent')
        end if
        call source%line('        type(parametric_model) :: design')
        call source%line('        type(coordinate_frame) :: frame')
        do kind=1,3
            if(any(d%links(ids)%frozen.and.d%links(ids)%kind==kind))then
                call source%line('        type(nurbs_'//trim(ranks(kind))//') :: fixed_'//trim(ranks(kind)))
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
                call d%model%get_definition(id,info)
                n=n+1
                key='('//integer_text(n)//') = '
                call source%statement('names'//key//quoted(d%model%name(id)))
                call source%statement('formulas'//key//quoted(info%inputs(1)%text))
            end do
            call source%line('        call design%set_parameters(names, formulas)')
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
                call source%statement('call design%get_'//trim(ranks(kind))//'('//quoted(d%model%name(id))//', '// &
                    patch_expression(kind,link%variant)//')')
                include(link%variant,kind)=.false.
            end associate
        end do
        call source%line('        if (.not. design%err%ok) error stop design%message()')
        call source%line('    end subroutine build_design')
        call source%line('')
    end subroutine

    subroutine write_feature(source,d,id,error)
        use forcad,only: linear_pattern,pattern_step
        use forcad_model_operations,only: pattern,instance,deformation
        use forcad_model_operations, only: work_frame,rectangle,circle,box,polyline,arc,cylinder,tube,extrusion,revolution,translation
        type(source_writer),intent(inout) :: source
        class(studio_design_t),intent(in) :: d
        integer,intent(in) :: id
        character(:),allocatable,intent(out) :: error
        type(design_definition) :: info
        character(:),allocatable :: op,args,key,profile,fixed
        integer :: i

        error=''
        call d%model%get_definition(id,info)
        call source%line('')
        key=quoted(d%model%name(id))
        if(info%source==0)then
            call source%line('        frame = world_frame')
            associate(f=>info%placement)
                if(any(f%origin/=0))call source%reals('frame%origin',f%origin)
                do i=1,3
                    if(f%axes(i,i)==1.and.count(f%axes(:,i)/=0)==1)cycle
                    call source%statement('frame%axes(:, '//integer_text(i)//') = ['//real_literal(f%axes(1,i))//', '// &
                        real_literal(f%axes(2,i))//', '//real_literal(f%axes(3,i))//']')
                end do
            end associate
        else
            profile=quoted(d%model%name(info%source))
        end if

        args=''
        if(info%detached)then
            fixed='fixed_'//trim(ranks(info%rank))
            call source%statement('call fixed_input_'//integer_text(id)//'('//fixed//')')
            op='add_snapshot'
            args=', '//fixed
        else
            select case(info%op)
            case(work_frame)
                op='set_frame'
            case(rectangle)
                op='rectangle'
            case(circle)
                op='circle'
            case(box)
                op='box'
            case(arc)
                op='arc'
            case(cylinder)
                op='cylinder'
            case(tube)
                op='tube'
            case(polyline)
                op='line'
                args=', '//vector(1)//', '//vector(4)
            case(extrusion)
                op='extrude'
                args=', '//profile//', '//input(1)
                if(size(info%inputs)==4)args=args//', direction='//vector(2)
            case(revolution)
                op='revolve'
                args=', '//profile//', '//vector(1)//', '//input(4)//', '//vector(5)
            case(pattern)
                op='pattern'
                associate(p=>info%pattern)
                    args=', '//profile//', geometry_pattern(mode='//trim(merge('linear_pattern  ','circular_pattern',p%mode==linear_pattern))// &
                        ', copies='//integer_text(p%copies)//', spacing='//trim(merge('pattern_step  ','pattern_extent',p%spacing==pattern_step))// &
                        '), direction='//vector(2)//', angle='//input(5)//', origin='//vector(6)
                end associate
            case(instance)
                op='instance'
                args=', '//profile//', '//integer_text(info%selector)
            case(deformation)
                op='deform'
                args=', '//profile//', '//integer_text(info%selector)//', '//vector(5)//', nc=int('//vector(1)// &
                    '), row=int('//input(4)//')'
                if(size(info%inputs)==8)args=args//', handle_weight='//input(8)
            case(translation)
                op='move'
                args=', '//profile//', '//vector(1)
            case default
                error='Unsupported design operation for '//d%model%name(id)
                return
            end select
            if(len(args)==0)then
                do i=1,size(info%inputs)
                    args=args//', '//input(i)
                end do
            end if
        end if
        if(info%source==0)args=args//', frame'
        if(info%frame_id>0)args=args//', frame_name='//quoted(d%model%name(info%frame_id))
        call source%statement('call design%'//op//'('//key//args//')')
        call source%line('        if (.not. design%err%ok) error stop design%message()')

    contains
        function input(j) result(text)
            integer,intent(in) :: j
            character(:),allocatable :: text
            associate(a=>info%inputs(j))
                if(allocated(a%text))then
                    text=quoted(a%text)
                else
                    text=real_literal(a%number)
                end if
            end associate
        end function

        function vector(first) result(text)
            integer,intent(in) :: first
            character(:),allocatable :: text
            character(64) :: number
            integer :: j,length

            length=0
            do j=first,first+2
                if(allocated(info%inputs(j)%text))length=max(length,len(info%inputs(j)%text))
            end do
            if(length==0)then
                text='['//input(first)//', '//input(first+1)//', '//input(first+2)//']'
                return
            end if
            text='[character('//integer_text(max(64,length))//') :: '
            do j=first,first+2
                if(j/=first)text=text//', '
                if(allocated(info%inputs(j)%text))then
                    text=text//input(j)
                else
                    write(number,'(g0)')info%inputs(j)%number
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
        call source%line('        type(nurbs_'//trim(ranks(kind))//'), intent(out) :: patch')
        do axis=1,kind
            call source%line('        real(rk) :: knots_'//directions(axis)//'('//integer_text(size(data%axes(axis)%knots))//')')
        end do
        call source%line('        real(rk) :: controls('//integer_text(size(data%points))//')')
        weights=''
        if(allocated(data%weights))then
            if(size(data%weights)>0)then
                call source%line('        real(rk) :: weights('//integer_text(size(data%weights))//')')
                weights=', Wc=weights'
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
        knots='knot=knots_u'
        if(kind>1)then
            knots='knot1=knots_u, knot2=knots_v'
            if(kind==3)knots=knots//', knot3=knots_w'
            degree='['//integer_list(data%degree(:kind))//']'
            do axis=2,kind
                wrap=wrap//', '//logical_literal(data%wrap(axis))
            end do
            wrap='['//wrap//']'
        end if
        call source%line('        call patch%set('//knots//', &')
        call source%line('            Xc=reshape(controls, ['//integer_text(points)//', '// &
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
        call source%line('        if (group%get_npatch() /= '//integer_text(size(definition%members))//') &')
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
        call source%line('        if (group%get_nconnection() /= '//integer_text(join_count)//') &')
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

end module studio_fortran_export
