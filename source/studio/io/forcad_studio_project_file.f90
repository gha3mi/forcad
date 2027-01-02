module forcad_studio_project_file
    use, intrinsic :: iso_c_binding, only: c_null_char,c_double,c_int
    use, intrinsic :: iso_fortran_env, only: int64,iostat_end
    use forcad_render, only: projection_uvw, default_mapping
    use forcad_core, only: rk
    use forcad_studio_core_transforms, only: studio_native_patch
    use forcad_studio_project_design, only: write_project_design,read_project_design,valid_design_frames
    use forcad_studio_dimensions, only: read_design_geometry
    use forcad_studio_patch_stream, only: write_patch,read_patch
    use forcad_studio_system_memory, only: indexable_shape
    use forcad_studio_patch, only: reference_grid_counts, studio_patch_catalog
    use forcad_studio_scene, only: studio_scene_t,frame_studio_scene,clear_material_history,move_studio_scene,prepare_texture_anchors, &
        scene_patch_appearance,restore_patch_appearance
    use forcad_studio_property_stream, only: appearance_fields,valid_appearance
    use forcad_studio_lights, only: light_set,resolve_lights,write_lights,read_lights, &
        read_environment,write_environment
    use forcad_studio_materials, only: material_definition,material_slots,write_materials,read_materials, &
        resolve_materials,resolve_definition,resolve_field,material_is_driven,valid_links,read_light,write_light, &
        valid_boundary,refresh_data_maps, &
        write_material_maps,read_material_maps
    use forcad_studio_textures, only: read_textures,write_textures,texture_count,texture_exists,texture_dimensions
    use forcad_studio_multipatch, only: multipatch_draft
    use forcad_studio_multipatch_stream, only: write_group,read_group
    use forcad_studio_patch_groups, only: multipatch_collection,count_multipatches,restore_multipatch_definitions, &
        clear_multipatch_history,move_multipatch_collection
    use forcad_studio_units, only: valid_unit_id,unitless
    use forcad_studio_project_view, only: viewport_settings,read_project_view,write_project_view
    use forcad_studio_document, only: studio_document_t, reset_document_session
    use forcad_studio_mesh, only: studio_mesh_t
    use forcad_studio_coordinate_frames, only: frame_collection,read_frames,write_frames
    use forcad_studio_project_fields, only: write_project_fields,read_project_fields,field_offset
    use forcad_studio_fields, only: field_store
    use forcad_studio_project_mesh, only: mesh_design_roots,write_project_meshes,read_project_meshes,rebind_project_meshes
    use forcad_studio_project_stream, only: write_text,read_text,remaining_file_units,integer_units
    use forcad_studio_project_folder, only: project_file_folder
    use qt, only: QDir_removeRecursively
    use forcad_studio_platform_files, only: temporary_private_directory,replace_file,last_path_separator, &
        create_private_file,current_directory,close_file,file_metadata,inspect_path,same_file,resolved_file_path

    implicit none(type, external)
    private
    public :: reset_studio_project
    public :: save_project_document,open_project_document,reset_project_document
    public :: write_patch,read_patch
    public :: read_project_data,install_project_document,write_project_data,record_project_save

    integer,parameter,public :: reading_meshes=-1,framing_geometry=-2,checking_interfaces=-3
    type,public :: project_read_t
        character(:),allocatable :: path,error
        integer :: threads=1,progress=0
        type(studio_patch_catalog),private :: patches
        type(studio_scene_t),private :: scene
        type(multipatch_collection),private :: assemblies
        type(studio_mesh_t),allocatable,private :: meshes(:)
        type(field_store),private :: fields
        type(frame_collection),private :: frames
        type(viewport_settings),allocatable,private :: view
        integer,private :: units,display,templates
    end type project_read_t

    type :: patch_record
        character(:),allocatable :: name,error
        class(*),allocatable :: geometry
        integer :: resolution(3)
    end type patch_record

    character(*), parameter :: signature='ForCAD Studio project'
    integer, parameter :: version=20,endian_marker=int(z'01020304')

contains
    subroutine reset_project_document(document,include_templates)
        type(studio_document_t), intent(inout) :: document
        logical, intent(in) :: include_templates

        call reset_studio_project(document%scene,document%multipatches,catalog=document%patches)
        if(allocated(document%project_path))deallocate(document%project_path)
        call document%set_directory()
        document%show_templates=include_templates
        document%model_unit=unitless
        document%display_unit=unitless
        document%frames=frame_collection()
        call reset_document_session(document)
    end subroutine reset_project_document

    subroutine open_project_document(document,path,error)
        type(studio_document_t), intent(inout) :: document
        character(*), intent(in) :: path
        character(:), allocatable, intent(out) :: error
        type(project_read_t),target :: project

        project%path=path
        call read_project_data(project)
        error=project%error
        if(len(error)==0)call install_project_document(project,document)
    end subroutine open_project_document

    subroutine save_project_document(document,path,error,remember_path)
        type(studio_document_t), intent(inout) :: document
        character(*), intent(in) :: path
        character(:), allocatable, intent(out) :: error
        logical, intent(in), optional :: remember_path

        call write_project_data(document,path,error,remember_path)
        if(len(error)/=0.or..not.present(remember_path))return
        if(remember_path)call record_project_save(document,path)
    end subroutine save_project_document

    subroutine record_project_save(document,path)
        type(studio_document_t),intent(inout) :: document
        character(*),intent(in) :: path

        if(allocated(document%project_path).and.allocated(document%project_directory))then
            if(document%project_path==path)then
                call document%mark_saved()
                return
            end if
        end if
        call remember_project_path(document,path)
    end subroutine record_project_save

    subroutine remember_project_path(document,path)
        type(studio_document_t), intent(inout) :: document
        character(*), intent(in) :: path

        document%project_path=path
        call document%set_directory(project_file_folder(path))
        call document%mark_saved()
    end subroutine remember_project_path

    subroutine reset_studio_project(scene,collection,catalog)
        type(studio_scene_t), intent(inout) :: scene
        type(multipatch_collection), intent(inout) :: collection
        type(studio_patch_catalog), intent(inout) :: catalog
        type(studio_patch_catalog) :: empty
        type(studio_scene_t) :: empty_scene
        integer :: kind

        call clear_material_history(scene)
        call clear_multipatch_history(collection)
        scene=empty_scene
        if(allocated(collection%groups))deallocate(collection%groups)
        call catalog%install(empty)
        do kind=1,3
            ! Keep the internal templates hidden until the user chooses one.
            allocate(scene%catalog(kind)%entries(catalog%patch_count(kind)))
        end do
    end subroutine reset_studio_project

    ! Borrow the stable document until atomic replacement succeeds. The caller
    ! records the new file path and saved state only after this routine returns.
    subroutine write_project_data(document,path,error,remember_path)
        type(studio_document_t),intent(inout) :: document
        logical,optional,intent(in) :: remember_path
        character(*),intent(in) :: path
        character(:),allocatable,intent(out) :: error
        character(:),allocatable :: staging,temporary,parent,backing
        integer :: unit,status,closed,separator,i
        type(material_definition) :: item
        type(light_set) :: lights
        integer,allocatable :: light_roots(:)
        integer(c_int) :: file
        logical :: removed,rebind
        type(field_offset),allocatable :: offsets(:)
        type(file_metadata) :: source,target

        error='Select a valid project file path.'
        if(len_trim(path)==0.or.index(path,c_null_char)/=0)return
        ! A dangling project parameter must never replace a valid file.
        do i=1,material_slots(document%scene%library)
            if(.not.material_is_driven(document%scene%library%items(i)))cycle
            error='A material references a missing project parameter.'
            item=document%scene%library%items(i)
            call resolve_definition(item,document%patches%design,error,document%model_unit)
            if(len(error)==0)call resolve_field(item,document%patches%design,error)
            if(len(error)>0)return
        end do
        error='Choose valid project and display units.'
        if(.not.valid_unit_id(document%model_unit).or..not.valid_unit_id(document%display_unit))return
        lights=document%scene%lights
        call resolve_lights(lights,document%patches%design,document%model_unit,document%frames,error,roots=light_roots)
        if(len(error)>0)return
        call mesh_design_roots(document%meshes,document%patches,document%model_unit,light_roots,error)
        if(len(error)>0)return
        error='Could not create a temporary file next to the project.'
        separator=last_path_separator(path)
        parent='.'
        if(separator>0)parent=path(:separator)
        staging=temporary_private_directory(parent,'.fcad-save.')
        if(len(staging)==0)return
        temporary=staging//'/project.fcad'
        file=create_private_file(current_directory,temporary)
        status=1
        if(file>=0)status=close_file(file)
        if(status==0)then
            open(newunit=unit,file=temporary,status='old',action='write', &
                access='stream',form='unformatted',iostat=status)
        end if
        if(status==0)then
            error='Could not write this project.'
            call write_document(unit,document,light_roots,status)
            if(status==0)call write_project_meshes(unit,document%meshes,document%patches,status)
            if(status==0)call write_frames(unit,document%frames,status)
            if(status==0)call write_project_view(unit,document%scene,document%view,status)
            if(status==0)call write_project_fields(unit,document,status,offsets)
            close(unit,iostat=closed)
            if(status==0.and.closed==0)then
                error='Could not replace the destination project file.'
                ! Exporting a copy must not leave the document dependent on
                ! that copy. Saving over its backing store does require rebinding.
                rebind=.false.
                if(present(remember_path))rebind=remember_path
                if(allocated(offsets).and..not.rebind.and.allocated(document%project_path))then
                    if(inspect_path(document%project_path,source))then
                        if(inspect_path(path,target))rebind=same_file(source,target)
                    end if
                end if
                if(replace_file(temporary,path)==0)then
                    error=''
                    if(allocated(offsets).and.rebind)then
                        backing=resolved_file_path(path)
                        if(len(backing)==0)backing=path
                        do i=1,size(offsets)
                            associate(data=>document%fields%entries(i)%data,offset=>offsets(i))
                                if(offset%position==0.or..not.data%is_indexed())cycle
                                call data%relink(backing,offset%position,offset%guard)
                                if(.not.data%err%ok)error='Saved the project but could not reopen the recorded results.'
                            end associate
                        end do
                    end if
                end if
            end if
        end if
        removed=QDir_removeRecursively(staging)
    end subroutine write_project_data

    ! Unassigned definitions are reusable. Deleted slots carry no material data.
    subroutine referenced_images(scene,used,status)
        type(studio_scene_t),intent(in) :: scene
        logical,allocatable,intent(out) :: used(:)
        integer,intent(out) :: status
        integer :: i,id
        allocate(used(texture_count(scene%textures)),source=.false.)
        status=1
        do i=1,material_slots(scene%library)
            id=scene%library%items(i)%texture
            if(id==0)cycle
            if(.not.texture_exists(scene%textures,id))return
            if(scene%library%items(i)%mapping%projection==projection_uvw)then
                if(.not.default_mapping%valid_uvw_extent(texture_dimensions(scene%textures,id)))return
            end if
            used(id)=.true.
        end do
        status=0
    end subroutine referenced_images

    subroutine write_project_images(unit,scene,status)
        integer,intent(in) :: unit
        type(studio_scene_t),intent(in) :: scene
        integer,intent(out) :: status
        integer,allocatable :: ids(:)
        logical,allocatable :: used(:)
        integer :: i,n

        call referenced_images(scene,used,status)
        if(status/=0)return
        allocate(ids(size(used)),source=0)
        n=0
        do i=1,size(used)
            if(.not.used(i))cycle
            n=n+1
            ids(i)=n
        end do
        call write_material_maps(unit,scene%library,status,ids)
        if(status==0)call write_textures(unit,scene%textures,used,status)
    end subroutine write_project_images

    subroutine read_project_images(unit,scene,status)
        integer,intent(in) :: unit
        type(studio_scene_t),intent(inout) :: scene
        integer,intent(out) :: status
        logical,allocatable :: used(:)

        call read_material_maps(unit,scene%library,status)
        if(status/=0)return
        call read_textures(unit,scene%textures,status)
        if(status/=0)return
        call referenced_images(scene,used,status)
        if(status/=0)return
        if(.not.all(used))status=1
        if(status==0)call refresh_data_maps(scene%library,scene%textures)
    end subroutine read_project_images

    logical function anchor_ids_in_range(scene,counts) result(ok)
        type(studio_scene_t),intent(in) :: scene
        integer,intent(in) :: counts(3)
        integer :: i
        ! A removed patch keeps its slot. Larger IDs could alias future patches.
        ok=.false.
        do i=1,material_slots(scene%library)
            associate(a=>scene%library%items(i)%anchor)
                if(all(a==0))cycle
                if(a(1)<2.or.a(1)>3)return
                if(a(2)<1.or.a(2)>counts(a(1)))return
            end associate
        end do
        ok=.true.
    end function

    subroutine write_document(unit,document,light_roots,status)
        integer,intent(in) :: unit
        type(studio_document_t),intent(in) :: document
        integer,intent(out) :: status
        integer :: counts(3),selection(3),kind,variant,index,present_flag,material(appearance_fields)
        integer,intent(in) :: light_roots(:)
        integer,allocatable :: bindings(:,:)
        class(*), allocatable :: geometry
        character(:), allocatable :: name

        status=1
        counts=[(document%patches%patch_count(kind),kind=1,3)]
        selection=[(document%patches%active_id(kind),kind=1,3)]
        if(.not.anchor_ids_in_range(document%scene,counts))return
        write(unit,iostat=status)signature,version,endian_marker,storage_size(0),storage_size(0.0_rk), &
            storage_size(0.0_c_double),document%model_unit,document%display_unit,merge(1,0,document%show_templates), &
            counts,selection,count_multipatches(document%multipatches)
        if(status/=0)return
        call write_project_design(unit,document%patches,bindings,status,light_roots)
        if(status/=0)return
        call write_materials(unit,document%scene%library,status)
        if(status/=0)return
        call write_light(unit,document%scene%light,status)
        if(status/=0)return
        call write_lights(unit,document%scene%lights,status)
        if(status/=0)return
        call write_environment(unit,document%scene%lights,status,document%scene%radiance)
        if(status/=0)return
        call write_project_images(unit,document%scene,status)
        if(status/=0)return
        do kind=1,3
            do variant=1,counts(kind)
                present_flag=merge(1,0,document%patches%patch_available(kind,variant))
                ! 0 is an empty slot, 1 stores NURBS data, higher values
                ! identify a Core output. Never store two sources of geometry.
                if(allocated(bindings))then
                    if(variant<=size(bindings,2))present_flag=present_flag+bindings(kind,variant)
                end if
                write(unit,iostat=status)present_flag
                if(status/=0)return
                if(present_flag==0)cycle
                name=document%patches%patch_name(kind,variant)
                material=scene_patch_appearance(document%scene,kind,variant)
                call write_text(unit,name,status)
                if(status/=0)return
                if(.not.valid_appearance(kind,material).or..not.valid_links(document%scene%library,material))then
                    status=1
                    return
                end if
                if(.not.valid_boundary(document%scene%library,kind,material))then
                    status=1
                    return
                end if
                write(unit,iostat=status)material,document%patches%patch_resolution(kind,variant)
                if(status/=0)return
                if(present_flag>1)cycle
                call document%patches%copy_geometry(kind,variant,geometry)
                status=1
                if(.not.allocated(geometry))return
                call write_patch(unit,kind,geometry,status)
                if(status/=0)return
            end do
        end do
        do index=1,count_multipatches(document%multipatches)
            call write_group(unit,document%multipatches%groups(index)%definition,status)
            if(status/=0)return
        end do
    end subroutine write_document

    subroutine read_project_data(project)
        type(project_read_t),target,intent(inout) :: project
        integer :: unit,status,closed
        type(multipatch_draft),allocatable :: definitions(:)
        character :: extra
        character(:),allocatable :: backing

        integer,allocatable :: light_roots(:)

        project%error='Could not read the selected project file.'
        if(len_trim(project%path)==0.or.index(project%path,c_null_char)/=0)return
        open(newunit=unit,file=project%path,status='old',action='read',access='stream',form='unformatted',iostat=status)
        if(status/=0)return
        call read_document(unit,project%patches,project%scene,definitions,project%units,project%display, &
            project%templates,project%error,project%threads,project%progress)
        if(len(project%error)==0)then
            !$omp atomic write
            project%progress=reading_meshes
            call read_project_meshes(unit,project%patches,project%meshes,status)
            if(status/=0)project%error='The project mesh data is incomplete or invalid.'
        end if
        if(len(project%error)==0)then
            call read_frames(unit,project%frames,status)
            if(status/=0)project%error='Invalid coordinate frame data in project.'
        end if
        if(len(project%error)==0)then
            call read_project_view(unit,project%scene,project%view,status)
            if(status/=0)project%error='Invalid or incomplete project view.'
        end if
        if(len(project%error)==0)then
            call resolve_lights(project%scene%lights,project%patches%design,project%units,project%frames,project%error,roots=light_roots)
        end if
        if(len(project%error)==0)then
            call mesh_design_roots(project%meshes,project%patches,project%units,light_roots,project%error)
        end if
        if(len(project%error)==0)then
            if(.not.valid_design_frames(project%patches,project%frames,light_roots))project%error='Invalid design bindings or working frames.'
        end if
        if(len(project%error)==0)then
            !$omp atomic write
            project%progress=checking_interfaces
            call restore_multipatch_definitions(project%assemblies,definitions,catalog=project%patches,meshes=project%meshes)
            if(remaining_file_units(unit)>0)then
                ! Use the path selected by the user, never a path from the file.
                backing=resolved_file_path(project%path)
                if(len(backing)==0)backing=project%path
                call read_project_fields(unit,backing,project%patches,project%assemblies,project%meshes,project%fields,status)
                if(status/=0)project%error='Invalid analysis data or unexpected data at the end of the project file.'
            end if
        end if
        if(len(project%error)==0)then
            read(unit,iostat=status)extra
            if(status==0)then
                project%error='Unexpected data at the end of the project file.'
            else if(status/=iostat_end)then
                project%error='Could not finish reading the project file.'
            end if
        end if
        close(unit,iostat=closed)
        if(len(project%error)>0)return
        if(closed/=0)then
            project%error='Could not close the project file.'
            return
        end if
        !$omp atomic write
        project%progress=framing_geometry
        if(.not.project%scene%framed)call frame_studio_scene(project%scene)
    end subroutine read_project_data

    subroutine install_project_document(project,document)
        type(project_read_t),intent(inout) :: project
        type(studio_document_t),intent(inout) :: document
        integer :: kind,variant,i,j

        call reset_document_session(document)
        call document%patches%install(project%patches)
        if(allocated(project%meshes))call rebind_project_meshes(project%meshes,document%patches)
        call clear_multipatch_history(document%multipatches)
        call move_multipatch_collection(project%assemblies,document%multipatches)
        ! Installation assigns fresh revisions to the already validated patches.
        do i=1,count_multipatches(document%multipatches)
            associate(entry=>document%multipatches%groups(i))
                do j=1,size(entry%revisions)
                    entry%revisions(j)=document%patches%patch_revision(entry%definition%kind,entry%definition%members(j))
                end do
            end associate
        end do
        document%frames%active=project%frames%active
        call move_alloc(project%frames%entries,document%frames%entries)
        call move_alloc(project%meshes,document%meshes)
        call move_alloc(project%view,document%view)
        do kind=1,size(project%scene%catalog)
            do variant=1,size(project%scene%catalog(kind)%entries)
                associate(entry=>project%scene%catalog(kind)%entries(variant))
                    if(entry%patch%valid)entry%revision=document%patches%patch_revision(kind,variant)
                end associate
            end do
        end do
        call clear_material_history(document%scene)
        call move_studio_scene(project%scene,document%scene)
        call prepare_texture_anchors(document%scene,document%patches)
        document%model_unit=project%units
        document%display_unit=project%display
        document%show_templates=project%templates==1
        call project%fields%move_to(document%fields)
        do i=1,document%fields%count()
            associate(entry=>document%fields%entries(i))
                entry%revision=document%field_revision(entry%target)
            end associate
        end do
        call remember_project_path(document,project%path)
    end subroutine install_project_document

    subroutine read_document(unit,staged,scene,definitions,units_id,display_unit,templates,error,threads,progress)
        integer,intent(in) :: threads
        integer,intent(inout) :: progress
        integer, intent(in) :: unit
        type(studio_patch_catalog), intent(out) :: staged
        type(studio_scene_t), intent(out) :: scene
        type(multipatch_draft), allocatable, intent(out) :: definitions(:)
        integer, intent(out) :: units_id,display_unit,templates
        character(:), allocatable, intent(out) :: error
        character(len(signature)) :: header
        integer :: file_version,endian,integer_bits,kernel_bits,ui_bits,counts(3),selection(3),groups,kind,variant
        integer,parameter :: batch_size=128
        type(patch_record),allocatable :: batch(:)
        integer :: status,index,member,first,n,i
        integer(int64) :: done,total

        error='This file is not a ForCAD Studio project.'
        read(unit,iostat=status)header,file_version,endian,integer_bits,kernel_bits,ui_bits
        if(status/=0)return
        if(header/=signature)return
        error='This ForCAD Studio project version or numeric encoding is unsupported.'
        if(file_version/=version)then
            error='This project version is unsupported. Studio requires FCAD format 20.'
            return
        end if
        if(endian/=endian_marker)return
        if(integer_bits/=storage_size(0).or.kernel_bits/=storage_size(0.0_rk).or.ui_bits/=storage_size(0.0_c_double))return
        error='The project file is incomplete or contains invalid document data.'
        read(unit,iostat=status)units_id,display_unit,templates,counts,selection,groups
        if(status/=0)return
        if(.not.valid_unit_id(units_id).or..not.valid_unit_id(display_unit))return
        if(any(counts<2).or.any(selection<1).or.any(selection>counts))return
        if(templates<0.or.templates>1)return
        if(groups<0)return
        if(sum(int(counts,int64))+5_int64*groups>remaining_file_units(unit)/integer_units)return
        call staged%allocate_entries(counts,selection,status)
        if(status/=0)return
        error='Invalid or incomplete project design.'
        call read_project_design(unit,staged,counts,status)
        if(status/=0)return
        error='Invalid or incomplete material library.'
        call read_materials(unit,scene%library,status)
        if(status/=0)return
        error='Invalid or incomplete project lighting.'
        call read_light(unit,scene%light,status)
        if(status/=0)return
        error='Invalid or incomplete project light sources.'
        call read_lights(unit,scene%lights,status)
        if(status/=0)return
        error='Invalid or incomplete project environment or panorama.'
        call read_environment(unit,scene%lights,status,scene%radiance)
        if(status/=0)return
        error='Invalid or incomplete project texture, mapping or material detail.'
        call read_project_images(unit,scene,status)
        if(status/=0)return
        if(.not.anchor_ids_in_range(scene,counts))return
        call resolve_materials(scene%library,staged%design,error,validate=.true.,model_unit=units_id)
        if(len(error)>0)return
        error='Invalid geometry, design or material reference in the project.'
        done=0
        total=sum(int(counts,int64))
        do kind=1,3
            allocate(scene%catalog(kind)%entries(counts(kind)),stat=status)
            if(status/=0)return
            do first=1,counts(kind),batch_size
                n=min(batch_size,counts(kind)-first+1)
                allocate(batch(n))
                do i=1,n
                    call read_patch_record(unit,kind,first+i-1,scene,staged,batch(i),status)
                    if(status/=0)then
                        if(allocated(batch(i)%error))error=batch(i)%error
                        return
                    end if
                end do
                !$omp parallel do default(none) shared(batch,staged,scene,first,kind,n) &
                !$omp if(threads>1.and.n>=16) num_threads(threads) schedule(dynamic,4)
                do i=1,n
                    if(.not.allocated(batch(i)%geometry))cycle
                    associate(entry=>scene%catalog(kind)%entries(first+i-1),record=>batch(i))
                        if(entry%visible)then
                            call staged%stage(kind,first+i-1,record%name,record%geometry,record%resolution,record%error,entry%patch)
                        else
                            call staged%stage(kind,first+i-1,record%name,record%geometry,record%resolution,record%error)
                        end if
                    end associate
                end do
                !$omp end parallel do
                do i=1,n
                    if(.not.allocated(batch(i)%error))cycle
                    if(len(batch(i)%error)>0)then
                        error=batch(i)%error
                        return
                    end if
                end do
                deallocate(batch)
                done=done+n
                !$omp atomic write
                progress=int(100*done/total)
            end do
            if(.not.staged%is_staged(kind,selection(kind)))return
        end do
        allocate(definitions(groups),stat=status)
        if(status/=0)return
        do index=1,groups
            call read_group(unit,definitions(index),status)
            if(status/=0)return
            associate(group=>definitions(index))
                do member=1,size(group%members)
                    variant=group%members(member)
                    if(.not.staged%is_staged(group%kind,variant))return
                    if(any(group%members(:member-1)==variant))return
                end do
            end associate
        end do
        error=''
    end subroutine read_document

    subroutine read_patch_record(unit,kind,variant,scene,staged,record,status)
        type(studio_patch_catalog),intent(inout) :: staged
        type(studio_native_patch) :: object
        integer,intent(in) :: unit,kind,variant
        type(studio_scene_t),intent(inout) :: scene
        type(patch_record),intent(out) :: record
        integer,intent(out) :: status
        integer :: present_flag,material(appearance_fields),id

        read(unit,iostat=status)present_flag
        if(status/=0)return
        if(present_flag==0.and.variant>2)return
        status=1
        if(present_flag<1)return
        id=present_flag-1
        if(id>0)then
            if(variant<=2.or..not.allocated(staged%design))return
            if(id>size(staged%design%links))return
            associate(link=>staged%design%links(id))
                if(link%kind/=kind.or.link%variant/=0.or.link%frozen)return
                link%variant=variant
                staged%design%handles(kind,variant)=id
            end associate
        end if
        call read_text(unit,record%name,status)
        if(status/=0)return
        read(unit,iostat=status)material,record%resolution
        if(status/=0)return
        status=1
        if(.not.valid_appearance(kind,material))return
        if(.not.valid_links(scene%library,material))return
        if(.not.valid_boundary(scene%library,kind,material))then
            record%error='Closed transmission requires a whole volume without partial face overrides.'
            return
        end if
        if(any(record%resolution<0))return
        if(.not.indexable_shape(reference_grid_counts(kind,record%resolution)))return
        if(id>0)then
            call read_design_geometry(staged%design,id,kind,object,record%error)
            if(len(record%error)>0)return
            call move_alloc(object%geometry,record%geometry)
            status=0
        else
            call read_patch(unit,kind,record%geometry,status)
            if(status/=0)return
        end if
        call restore_patch_appearance(scene,kind,variant,material)
    end subroutine read_patch_record

end module forcad_studio_project_file
