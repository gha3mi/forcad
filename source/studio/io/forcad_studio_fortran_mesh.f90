module forcad_studio_fortran_mesh
    use forcad_studio_document, only: studio_document_t
    use forcad_studio_fortran_text, only: source_writer,quoted,real_literal,logical_literal
    use forcad_studio_mesh, only: studio_mesh_t,mesh_rule_t
    use forcad_studio_units, only: display_length
    use forcad_studio_labels, only: integer_text
    use forcad_core, only: rk
    implicit none(type,external)
    private
    public :: write_mesh_calls,write_mesh_routines

    character(8),parameter :: patch_arrays(3)=[character(8)::'curves','surfaces','volumes']
    character(18),parameter :: assembly_arrays(3)=[character(18)::'curve_assemblies','surface_assemblies','volume_assemblies']
    character(7),parameter :: geometry_ranks(3)=[character(7)::'curve','surface','volume']

    character(48),parameter :: assembly_resolution(3)=[character(48):: &
        'counts=samples(1,:)','counts=samples(:2,:), synchronize=.false.','counts=samples, synchronize=.false.']

contains

    subroutine write_mesh_calls(source,document)
        type(source_writer),intent(inout) :: source
        type(studio_document_t),intent(in) :: document
        integer :: i

        do i=1,document%mesh_count()
            if(source%status/=0)return
            call source%line('    call build_mesh_'//integer_text(i)//'()')
        end do
    end subroutine write_mesh_calls

    subroutine write_mesh_routines(source,document,rules,current)
        type(mesh_rule_t),intent(in) :: rules(:)
        logical,intent(in) :: current(:)
        type(source_writer),intent(inout) :: source
        type(studio_document_t),intent(in) :: document
        logical :: sampled
        integer :: i,group

        sampled=.false.
        do i=1,document%mesh_count()
            if(source%status/=0)return
            associate(mesh=>document%meshes(i))
                if(current(i))then
                    group=document%mesh_source(i)
                    call write_mesh_recipe(source,document,mesh,i,group,rules(i))
                    sampled=sampled.or..not.allocated(mesh%connected_cells)
                else
                    call write_mesh_snapshot(source,mesh,i)
                end if
            end associate
        end do
        if(sampled)call write_sampling_helpers(source)
        if(document%mesh_count()>0)call write_vtk_helper(source)
    end subroutine write_mesh_routines

    subroutine write_mesh_recipe(source,document,mesh,id,group,rule)
        type(source_writer),intent(inout) :: source
        type(studio_document_t),intent(in) :: document
        type(studio_mesh_t),intent(in) :: mesh
        integer,intent(in) :: id,group
        type(mesh_rule_t),intent(in) :: rule
        character(:),allocatable :: number,geometry,part_count,rank
        integer :: i
        logical :: connected,dynamic

        number=integer_text(id)
        part_count=integer_text(size(mesh%parts))
        rank=integer_text(mesh%kind)
        connected=allocated(mesh%connected_cells)
        dynamic=allocated(rule%inputs).or.mesh%target_size>0
        if(group>0)then
            geometry=trim(assembly_arrays(mesh%kind))//'('//integer_text(group)//')'
        else
            geometry=trim(patch_arrays(mesh%kind))//'('//integer_text(mesh%variant)//')'
        end if

        call source%line('')
        call source%line('    subroutine build_mesh_'//number//'()')
        call source%line('        integer :: samples(3,'//part_count//')')
        if(connected.or.dynamic)then
            call source%line('        type(multipatch_'//trim(geometry_ranks(mesh%kind))//') :: assembly')
            call source%line('        type(diagnostic) :: issue')
        end if
        if(connected)then
            call source%line('        type(mesh) :: joined')
            call source%line('        logical :: ok')
        end if
        if(dynamic)then
            call source%line('        integer, allocatable :: requested(:,:), resolved(:,:)')
            if(mesh%target_size>0.and.mesh%kind==1)call source%line('        integer, allocatable :: segments(:)')
        else
            call source%line('        integer :: counts('//integer_text(3*size(mesh%parts))//')')
        end if
        if(connected.or.dynamic)then
            if(group>0)then
                call source%line('        assembly='//geometry)
            else
                call source%line('        call assembly%add_patch('//geometry//')')
                call source%line('        if(.not.assembly%err%ok) error stop assembly%err%get_message()')
            end if
        end if
        if(dynamic)then
            call write_mesh_sizing(source,document,mesh,rule)
        else
            call source%integers('counts',[(mesh%parts(i)%samples,i=1,size(mesh%parts))])
            call source%line('        samples=reshape(counts,shape(samples))')
        end if
        if(connected)then
            call source%line('        call assembly%sample('//trim(assembly_resolution(mesh%kind))//')')
            call source%line('        if(.not.assembly%err%ok) error stop assembly%err%get_message()')
            call source%line('        call joined%from_samples(assembly,ok,issue)')
            call source%line('        if(.not.ok) error stop issue%get_message()')
            call source%line("        call write_mesh_vtk('mesh_"//number//".vtk',"//rank//",joined%points,joined%cells, &")
            call source%line('            product(samples(:'//rank//',:)-1,dim=1))')
        else
            call source%line("        call sample_mesh('mesh_"//number//".vtk', "//geometry//', '//rank//', samples)')
        end if
        call source%line('    end subroutine build_mesh_'//number)
    end subroutine write_mesh_recipe

    ! Export formulas already rebound to the current parameter names. Ask
    ! Core for target sampling and synchronization again after a design edit.
    subroutine write_mesh_sizing(source,document,mesh,rule)
        use, intrinsic :: iso_c_binding,only: c_double
        type(source_writer),intent(inout) :: source
        type(studio_document_t),intent(in) :: document
        type(studio_mesh_t),intent(in) :: mesh
        type(mesh_rule_t),intent(in) :: rule
        character(:),allocatable :: rank,fields,target,key
        integer :: i,n,serial
        logical :: physical

        rank=integer_text(mesh%kind)
        physical=mesh%target_size>0
        target=real_literal(mesh%target_size)
        if(allocated(rule%inputs))then
            n=merge(1,mesh%kind,physical)
            fields=integer_text(n)
            call source%line('        block')
            call source%line('        character(32) :: labels('//fields//')')
            call source%line('        character('//integer_text(len(rule%text))//') :: formulas('//fields//')')
            call source%line('        real(rk) :: values('//fields//')')
            call source%line('        integer :: powers(2,'//fields//')')
            serial=0
            do i=1,n
                do
                    serial=serial+1
                    key='MeshInput'//integer_text(serial)
                    if(document%patches%design%model%id(key)==0)exit
                end do
                call source%statement('labels('//integer_text(i)//') = '//quoted(key))
                call source%statement('formulas('//integer_text(i)//') = '//quoted(rule%text(i)))
            end do
            call source%line('        call design%evaluate_inputs(labels, formulas, values, powers)')
            call source%line('        if(.not.design%err%ok) error stop design%message()')
            if(physical)then
                call source%line("        if(any(powers(:,1)/=[1,0])) error stop 'Mesh target must be a length.'")
                target='values(1)*'//real_literal(real(display_length(1.0_c_double,document%patches%design%unit,document%model_unit),rk))
            else
                call source%line('        if(any(powers/=0).or.any(values/=anint(values)).or.any(values<1).or. &')
                call source%line("            any(values>topology%axis_cell_limit("//rank//",1))) error stop 'Invalid cell counts.'")
                call source%line('        requested=spread(nint(values),dim=2,ncopies=size(samples,2))')
            end if
        end if
        if(physical)then
            if(mesh%kind==1)then
                call source%statement('call assembly%target_samples('//target//',segments,issue)')
                call source%line('        if(issue%ok)requested=reshape(segments,[1,size(segments)])')
            else
                call source%statement('call assembly%target_samples('//target//',requested,issue)')
            end if
            call source%line('        if(.not.issue%ok) error stop issue%get_message()')
            call source%line('        requested=requested-1')
        end if
        if(allocated(rule%inputs))call source%line('        end block')
        call source%statement('call assembly%resolve_mesh_cells(requested,resolved,issue,synchronize='// &
            logical_literal(mesh%synchronize)//',conforming='//logical_literal(allocated(mesh%connected_cells))//')')
        call source%line('        if(.not.issue%ok) error stop issue%get_message()')
        call source%line('        samples=1')
        call source%line('        samples(:'//rank//',:)=resolved+1')
    end subroutine write_mesh_sizing

    subroutine write_mesh_snapshot(source,mesh,id)
        type(source_writer),intent(inout) :: source
        type(studio_mesh_t),intent(in) :: mesh
        integer,intent(in) :: id
        character(:),allocatable :: number,part_count,point_shape,cell_shape
        real(rk),allocatable :: points(:,:)
        integer,allocatable :: cells(:,:),cell_counts(:)
        integer :: nodes,elements,width,i,node_offset,element_offset,num_nodes,num_elements

        if(.not.allocated(mesh%parts))then
            source%status=1
            return
        end if
        if(size(mesh%parts)==0.or.mesh%kind<1.or.mesh%kind>3)then
            source%status=1
            return
        end if
        if(allocated(mesh%connected_points).neqv.allocated(mesh%connected_cells))then
            source%status=1
            return
        end if
        do i=1,size(mesh%parts)
            if(.not.allocated(mesh%parts(i)%points).or..not.allocated(mesh%parts(i)%cells))then
                source%status=1
                return
            end if
        end do

        number=integer_text(id)
        part_count=integer_text(size(mesh%parts))
        width=2**mesh%kind
        cell_counts=[(size(mesh%parts(i)%cells,1),i=1,size(mesh%parts))]
        if(allocated(mesh%connected_points))then
            points=mesh%connected_points
            cells=mesh%connected_cells
        else
            nodes=sum([(size(mesh%parts(i)%points,1),i=1,size(mesh%parts))])
            elements=sum(cell_counts)
            allocate(points(nodes,3),source=0.0_rk)
            allocate(cells(elements,width))
            node_offset=0
            element_offset=0
            do i=1,size(mesh%parts)
                associate(part=>mesh%parts(i))
                    num_nodes=size(part%points,1)
                    num_elements=cell_counts(i)
                    points(node_offset+1:node_offset+num_nodes,:size(part%points,2))=part%points
                    cells(element_offset+1:element_offset+num_elements,:)=part%cells+node_offset
                    node_offset=node_offset+num_nodes
                    element_offset=element_offset+num_elements
                end associate
            end do
        end if

        point_shape=integer_text(size(points,1))//','//integer_text(size(points,2))
        cell_shape=integer_text(size(cells,1))//','//integer_text(width)
        call source%line('')
        call source%line('    subroutine build_mesh_'//number//'()')
        call source%line('        real(rk), allocatable :: coordinates(:)')
        call source%line('        integer, allocatable :: connectivity(:)')
        call source%line('        integer :: cell_counts('//part_count//')')
        call source%line('        allocate(coordinates('//integer_text(size(points))//'), '// &
            'connectivity('//integer_text(size(cells))//'))')
        call source%reals('coordinates',reshape(points,[size(points)]))
        call source%integers('connectivity',reshape(cells,[size(cells)]))
        call source%integers('cell_counts',cell_counts)
        call source%line("        call write_mesh_vtk('mesh_"//number//".vtk', "//integer_text(mesh%kind)//', &')
        call source%line('            reshape(coordinates,['//point_shape//']), reshape(connectivity,['//cell_shape//']), cell_counts)')
        call source%line('    end subroutine build_mesh_'//number)
    end subroutine write_mesh_snapshot

    subroutine write_sampling_helpers(source)
        type(source_writer),intent(inout) :: source
        character(:),allocatable :: rank_type
        character(20),parameter :: resolution(3)=[character(20)::'samples(1,1)','samples(:2,1)','samples(:,1)']
        integer :: kind

        call write_lines(source,[character(132):: &
            '', &
            '    subroutine sample_mesh(filename, geometry, kind, samples)', &
            '        character(*), intent(in) :: filename', &
            '        class(*), intent(in) :: geometry', &
            '        integer, intent(in) :: kind, samples(:,:)', &
            '        real(rk), allocatable :: points(:,:)', &
            '        integer, allocatable :: cells(:,:)', &
            '        integer :: node_offsets(0:size(samples,2)), cell_offsets(0:size(samples,2)), i', &
            '', &
            '        node_offsets(0)=0', &
            '        cell_offsets(0)=0', &
            '        do i=1,size(samples,2)', &
            '            node_offsets(i)=node_offsets(i-1)+product(samples(:kind,i))', &
            '            cell_offsets(i)=cell_offsets(i-1)+product(samples(:kind,i)-1)', &
            '        end do', &
            '        allocate(points(node_offsets(size(samples,2)),3),source=0._rk)', &
            '        allocate(cells(cell_offsets(size(samples,2)),2**kind))', &
            '        select type(geometry)'])
        do kind=1,3
            rank_type=trim(geometry_ranks(kind))
            call source%line('        type is('//rank_type//')')
            call source%line('            block')
            call source%line('                type('//rank_type//') :: patch')
            call source%line('                patch=geometry')
            call source%line('                call patch%sample(counts='//trim(resolution(kind))//')')
            call write_lines(source,[character(132):: &
                "                if(.not.patch%err%ok)error stop 'ForCAD could not sample a patch mesh.'", &
                '                call store_mesh_part(points,cells,node_offsets,cell_offsets,1, &', &
                '                    patch%samples(),patch%sample_cells())', &
                '            end block'])
        end do
        do kind=1,3
            rank_type=trim(geometry_ranks(kind))
            call source%line('        type is(multipatch_'//rank_type//')')
            call source%line('            block')
            call source%line('                type(multipatch_'//rank_type//') :: assembly')
            call source%line('                assembly=geometry')
            call source%line('                call assembly%sample('//trim(assembly_resolution(kind))//')')
            call write_lines(source,[character(132):: &
                "                if(.not.assembly%err%ok)error stop 'ForCAD could not sample a multipatch mesh.'", &
                '                do i=1,assembly%patch_count()', &
                '                    associate(patch=>assembly%patch(i))', &
                '                        call store_mesh_part(points,cells,node_offsets,cell_offsets,i, &', &
                '                            patch%samples(),patch%sample_cells())', &
                '                    end associate', &
                '                end do'])
            call source%line('            end block')
        end do
        call write_lines(source,[character(132):: &
            '        class default', &
            "            error stop 'Unsupported ForCAD mesh source.'", &
            '        end select', &
            '        call write_mesh_vtk(filename,kind,points,cells,cell_offsets(1:)-cell_offsets(:size(samples,2)-1))', &
            '    end subroutine sample_mesh', &
            '', &
            '    subroutine store_mesh_part(points,cells,node_offsets,cell_offsets,i,local_points,local_cells)', &
            '        real(rk), intent(inout) :: points(:,:)', &
            '        integer, intent(inout) :: cells(:,:)', &
            '        integer, intent(in) :: node_offsets(0:),cell_offsets(0:),i,local_cells(:,:)', &
            '        real(rk), intent(in) :: local_points(:,:)', &
            '', &
            '        if(size(local_points,1)/=node_offsets(i)-node_offsets(i-1).or. &', &
            '            size(local_cells,1)/=cell_offsets(i)-cell_offsets(i-1).or. &', &
            '            size(local_points,2)>size(points,2).or.size(local_cells,2)/=size(cells,2)) &', &
            "            error stop 'ForCAD returned unexpected mesh dimensions.'", &
            '        points(node_offsets(i-1)+1:node_offsets(i),:size(local_points,2))=local_points', &
            '        cells(cell_offsets(i-1)+1:cell_offsets(i),:)=local_cells+node_offsets(i-1)', &
            '    end subroutine store_mesh_part'])
    end subroutine write_sampling_helpers

    subroutine write_vtk_helper(source)
        type(source_writer),intent(inout) :: source

        call write_lines(source,[character(132):: &
            '', &
            '    subroutine write_mesh_vtk(filename,kind,points,cells,cell_counts)', &
            '        character(*), intent(in) :: filename', &
            '        integer, intent(in) :: kind,cell_counts(:)', &
            '        real(rk), contiguous, intent(in) :: points(:,:)', &
            '        integer, contiguous, intent(in) :: cells(:,:)', &
            '        integer, parameter :: vtk_types(3)=[3,9,12]', &
            '        real(rk), allocatable :: patch_ids(:,:)', &
            '        integer :: i,offset', &
            '', &
            '        if(size(cell_counts)==1)then', &
            "            call topology%export_vtk(filename,points,cells,vtk_types(kind),encoding='BINARY')", &
            '            return', &
            '        end if', &
            '        allocate(patch_ids(size(cells,1),1))', &
            '        offset=0', &
            '        do i=1,size(cell_counts)', &
            '            patch_ids(offset+1:offset+cell_counts(i),1)=real(i,rk)', &
            '            offset=offset+cell_counts(i)', &
            '        end do', &
            "        call topology%export_vtk(filename,points,cells,vtk_types(kind),encoding='BINARY', &", &
            "            cell_data=patch_ids,cell_field_names=['patch_id'])", &
            '    end subroutine write_mesh_vtk'])
    end subroutine write_vtk_helper

    subroutine write_lines(source,lines)
        type(source_writer),intent(inout) :: source
        character(*),intent(in) :: lines(:)
        integer :: i

        do i=1,size(lines)
            call source%line(trim(lines(i)))
        end do
    end subroutine write_lines

end module forcad_studio_fortran_mesh
