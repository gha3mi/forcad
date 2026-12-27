module studio_project_file
    use, intrinsic :: iso_c_binding, only: c_null_char,c_double,c_int
    use, intrinsic :: iso_fortran_env, only: int64,iostat_end
    use forcad_raster, only: raster_light,projection_planar,projection_uvw
    use forcad_texture, only: valid_uvw_extent
    use studio_forcad, only: rk,studio_native_patch
    use studio_project_design, only: write_project_design,read_project_design,valid_design_frames
    use studio_dimensions, only: read_design_geometry
    use studio_patch_stream, only: write_patch,read_patch
    use studio_system_memory, only: indexable_shape
    use studio_single_patch, only: reference_grid_counts
    use studio_single_patch, only: studio_patch_catalog,allocate_studio_patch_catalog,stage_studio_patch, &
        install_studio_patch_catalog,studio_patch_is_staged,studio_patch_resolution,single_patch_count, &
        single_patch_available,active_patch_id,single_patch_name,copy_single_patch_geometry,single_patch_revision
    use studio_scene, only: studio_scene_t,frame_studio_scene,clear_material_history,move_studio_scene,prepare_texture_anchors, &
        scene_patch_appearance,restore_patch_appearance
    use studio_property_stream, only: appearance_fields,valid_appearance
    use studio_lights, only: light_set,light_count,uses_shadows,resolve_lights,write_lights,read_lights, &
        uses_environment,read_environment,write_environment
    use studio_materials, only: material_definition,material_count,material_slots,write_materials,read_materials, &
        resolve_materials,resolve_definition,resolve_field,material_is_driven,valid_links,read_light,write_light,same_light,has_position, &
        same_output,display_version,uses_detail,detail_version,uses_optics,optics_version,mapping_version,first_mapping,valid_boundary,refresh_data_maps, &
        write_material_maps,read_material_maps
    use studio_textures, only: read_textures,write_textures,texture_count,texture_exists,texture_dimensions
    use studio_multipatch, only: multipatch_draft
    use studio_multipatch_stream, only: write_group,read_group
    use studio_multipatch_collection, only: multipatch_collection,count_multipatches,restore_multipatch_definitions, &
        clear_multipatch_history,move_multipatch_collection
    use studio_units, only: valid_unit_id,unitless
    use studio_document, only: studio_document_t,reset_document_session,mark_document_saved,set_document_project_directory
    use studio_mesh, only: studio_mesh_t
    use studio_coordinate_frames, only: frame_collection,read_frames,write_frames
    use studio_project_mesh, only: mesh_design_roots,write_project_meshes,read_project_meshes,rebind_project_meshes
    use studio_project_stream, only: write_text,read_text,remaining_file_units,integer_units
    use studio_project_folder, only: project_file_folder
    use qt, only: QDir_removeRecursively
    use studio_platform_files, only: temporary_private_directory,replace_file,last_path_separator, &
        create_private_file,current_directory,close_file
    implicit none(type, external)
    private
    public :: save_studio_project,open_studio_project,reset_studio_project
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
        type(frame_collection),private :: frames
        integer,private :: units,display,templates
    end type project_read_t

    type :: patch_record
        character(:),allocatable :: name,error
        class(*),allocatable :: geometry
        integer :: resolution(3)
    end type patch_record

    character(*), parameter :: signature='ForCAD Studio project'
    integer, parameter :: lights_version=14,shadows_version=15,environment_version=16
    integer, parameter :: version=mapping_version,endian_marker=int(z'01020304')
    ! Versions 4 onward use the same per-patch appearance record.
    integer, parameter :: fields_by_version(version)=[5,5,7,spread(appearance_fields,1,version-3)]

contains
    subroutine reset_project_document(document,include_templates)
        type(studio_document_t), intent(inout) :: document
        logical, intent(in) :: include_templates

        call reset_studio_project(document%scene,document%multipatches,catalog=document%patches)
        if(allocated(document%project_path))deallocate(document%project_path)
        call set_document_project_directory(document)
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
        type(project_read_t) :: project

        project%path=path
        call read_project_data(project)
        error=project%error
        if(len(error)==0)call install_project_document(project,document)
    end subroutine open_project_document

    subroutine install_project_document(project,document)
        type(project_read_t),intent(inout) :: project
        type(studio_document_t),intent(inout) :: document

        call reset_document_session(document)
        call install_studio_project(project,document%scene,document%multipatches,document%model_unit,document%display_unit, &
            document%show_templates,document%patches,document%meshes,document%frames)
        call remember_project_path(document,project%path)
    end subroutine install_project_document

    subroutine save_project_document(document,path,error,remember_path)
        type(studio_document_t), intent(inout) :: document
        character(*), intent(in) :: path
        character(:), allocatable, intent(out) :: error
        logical, intent(in), optional :: remember_path

        call write_project_data(document,path,error)
        if(len(error)/=0.or..not.present(remember_path))return
        if(remember_path)call record_project_save(document,path)
    end subroutine save_project_document

    ! The writer only borrows a stable document. History and paths are
    ! updated by the caller after a successful atomic replacement.
    subroutine write_project_data(document,path,error)
        type(studio_document_t),intent(in) :: document
        character(*),intent(in) :: path
        character(:),allocatable,intent(out) :: error

        call save_studio_project(path,document%scene,document%multipatches,document%model_unit,document%display_unit, &
            error,document%show_templates,catalog=document%patches,meshes=document%meshes,frames=document%frames)
    end subroutine write_project_data

    subroutine record_project_save(document,path)
        type(studio_document_t),intent(inout) :: document
        character(*),intent(in) :: path

        if(allocated(document%project_path).and.allocated(document%project_directory))then
            if(document%project_path==path)then
                call mark_document_saved(document)
                return
            end if
        end if
        call remember_project_path(document,path)
    end subroutine record_project_save

    subroutine remember_project_path(document,path)
        type(studio_document_t), intent(inout) :: document
        character(*), intent(in) :: path

        document%project_path=path
        call set_document_project_directory(document,project_file_folder(path))
        call mark_document_saved(document)
    end subroutine remember_project_path

    subroutine reset_studio_project(scene,collection,catalog)
        type(studio_scene_t), intent(inout) :: scene
        type(multipatch_collection), intent(inout) :: collection
        type(studio_patch_catalog), intent(inout), optional :: catalog
        type(studio_patch_catalog) :: empty
        type(studio_scene_t) :: empty_scene
        integer :: kind

        call clear_material_history(scene)
        call clear_multipatch_history(collection)
        scene=empty_scene
        if(allocated(collection%groups))deallocate(collection%groups)
        call install_studio_patch_catalog(empty,catalog=catalog)
        do kind=1,3
            ! Keep the internal templates hidden until the user chooses one.
            allocate(scene%catalog(kind)%entries(single_patch_count(kind,catalog=catalog)))
        end do
    end subroutine reset_studio_project

    subroutine save_studio_project(path,scene,collection,units_id,display_unit,error,include_templates,catalog,meshes,frames)
        character(*), intent(in) :: path
        type(studio_scene_t), intent(in) :: scene
        type(multipatch_collection), intent(in) :: collection
        integer, intent(in) :: units_id,display_unit
        character(:), allocatable, intent(out) :: error
        logical, intent(in), optional :: include_templates
        type(studio_patch_catalog), intent(in), optional :: catalog
        type(frame_collection), optional,intent(in) :: frames
        type(studio_mesh_t), allocatable, intent(in), optional :: meshes(:)
        character(:),allocatable :: staging,temporary,parent
        integer :: unit,status,closed,templates,separator,i
        type(material_definition) :: item
        type(light_set) :: lights
        integer,allocatable :: light_roots(:)
        integer(c_int) :: file
        logical :: removed,linked_meshes

        error='Select a valid project file path.'
        if(len_trim(path)==0.or.index(path,c_null_char)/=0)return
        ! A dangling project parameter must never replace a valid file.
        do i=1,material_slots(scene%library)
            if(.not.material_is_driven(scene%library%items(i)))cycle
            error='A material references a missing project parameter.'
            if(.not.present(catalog))return
            item=scene%library%items(i)
            call resolve_definition(item,catalog%design,error,units_id)
            if(len(error)==0)call resolve_field(item,catalog%design,error)
            if(len(error)>0)return
        end do
        error='Choose valid project and display units.'
        if(.not.valid_unit_id(units_id).or..not.valid_unit_id(display_unit))return
        lights=scene%lights
        if(present(catalog))then
            call resolve_lights(lights,catalog%design,units_id,frames,error,roots=light_roots)
        else
            call resolve_lights(lights,unit=units_id,frames=frames,error=error,roots=light_roots)
        end if
        if(len(error)>0)return
        call mesh_design_roots(meshes,catalog,units_id,light_roots,error,linked_meshes)
        if(len(error)>0)return
        error='Could not create a temporary file next to the project.'
        templates=0
        if(present(include_templates))templates=merge(1,0,include_templates)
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
            call write_document(unit,scene,collection,units_id,display_unit,templates,status,catalog,light_roots,linked_meshes)
            if(status==0)call write_project_meshes(unit,meshes,catalog,status)
            if(status==0.and.present(frames))then
                if(frames%count()>0)call write_frames(unit,frames,status)
            end if
            close(unit,iostat=closed)
            if(status==0.and.closed==0)then
                error='Could not replace the destination project file.'
                if(replace_file(temporary,path)==0)error=''
            end if
        end if
        removed=QDir_removeRecursively(staging)
    end subroutine save_studio_project

    ! Use the oldest layout that represents the live project. Unassigned
    ! definitions are reusable, while deleted slots carry no material data.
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
                if(.not.valid_uvw_extent(texture_dimensions(scene%textures,id)))return
            end if
            used(id)=.true.
        end do
        status=0
    end subroutine referenced_images

    subroutine write_project_images(unit,scene,file_version,status)
        integer,intent(in) :: unit,file_version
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
        call write_material_maps(unit,scene%library,status,file_version,ids)
        if(status==0)call write_textures(unit,scene%textures,used,status)
    end subroutine write_project_images

    subroutine read_project_images(unit,scene,file_version,status)
        integer,intent(in) :: unit,file_version
        type(studio_scene_t),intent(inout) :: scene
        integer,intent(out) :: status
        logical,allocatable :: used(:)

        call read_material_maps(unit,scene%library,status,file_version)
        if(status/=0)return
        status=1
        if(image_version(scene)>file_version)return
        call read_textures(unit,scene%textures,status)
        if(status/=0)return
        call referenced_images(scene,used,status)
        if(.not.all(used).or.(file_version<8.and.size(used)==0))status=1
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

    integer function image_version(scene) result(number)
        type(studio_scene_t),intent(in) :: scene
        integer :: i

        number=merge(8,0,has_position(scene%light))
        do i=1,material_slots(scene%library)
            associate(item=>scene%library%items(i))
                if(any(item%bindings(first_mapping:)>0))then
                    number=mapping_version
                    return
                end if
                if(uses_optics(item))number=max(number,optics_version)
                if(uses_detail(item).or.item%encoded_field)number=max(number,detail_version)
                if(item%texture==0)cycle
                if(item%anchor(1)>0)number=max(number,12)
                if(item%mapping%patch_local)number=max(number,11)
                if(item%mapping%projection==projection_uvw)number=max(number,10)
                if(allocated(item%inputs))then
                    number=max(number,9)
                else if(item%field/='')then
                    number=max(number,8)
                else
                    number=max(number,merge(7,6,item%mapping%projection>projection_planar))
                end if
            end associate
        end do
    end function image_version

    integer function document_version(scene,counts,catalog) result(number)
        type(studio_scene_t),intent(in) :: scene
        integer,intent(in) :: counts(3)
        type(studio_patch_catalog),intent(in),optional :: catalog
        integer :: kind,id

        if(present(catalog))then
            if(allocated(catalog%design))then
                associate(d=>catalog%design)
                    if(allocated(d%links))then
                        id=d%model%definition_count()
                        if(any(d%links(:id)%pattern).or.any(d%links(:id)%deformation))then
                            number=version
                            return
                        end if
                    end if
                end associate
            end if
        end if
        number=image_version(scene)
        if(number>=detail_version)return
        if(uses_environment(scene%lights))then
            number=environment_version
            return
        end if
        if(light_count(scene%lights)>0)then
            number=merge(shadows_version,lights_version,uses_shadows(scene%lights))
            return
        end if
        if(.not.same_output(scene%light,raster_light()))number=display_version
        if(number>0)return
        number=5
        if(.not.same_light(scene%light,raster_light()))return
        number=4
        if(material_count(scene%library)>0)return
        number=2
        do kind=1,3
            if(.not.allocated(scene%catalog(kind)%entries))cycle
            associate(entries=>scene%catalog(kind)%entries)
                do id=1,min(counts(kind),size(entries))
                    if(entries(id)%metallic==-1.and.entries(id)%roughness==-1)cycle
                    if(.not.single_patch_available(kind,id,catalog))cycle
                    number=3
                    return
                end do
            end associate
        end do
    end function document_version

    subroutine write_document(unit,scene,collection,units_id,display_unit,templates,status,catalog,light_roots,linked_meshes)
        integer, intent(in) :: unit,units_id,display_unit,templates
        type(studio_scene_t), intent(in) :: scene
        type(multipatch_collection), intent(in) :: collection
        integer, intent(out) :: status
        type(studio_patch_catalog), intent(in), optional :: catalog
        integer :: counts(3),selection(3),kind,variant,index,present_flag,material(appearance_fields)
        logical,intent(in) :: linked_meshes
        integer,intent(in) :: light_roots(:)
        integer :: file_version,fields
        integer,allocatable :: bindings(:,:)
        class(*), allocatable :: geometry
        character(:), allocatable :: name

        status=1
        if(.not.valid_unit_id(units_id).or..not.valid_unit_id(display_unit))return
        counts=[(single_patch_count(kind,catalog=catalog),kind=1,3)]
        selection=[(active_patch_id(kind,catalog=catalog),kind=1,3)]
        file_version=document_version(scene,counts,catalog)
        if(linked_meshes)file_version=version
        if(.not.anchor_ids_in_range(scene,counts))return
        fields=fields_by_version(file_version)
        write(unit,iostat=status)signature,file_version,endian_marker,storage_size(0),storage_size(0.0_rk), &
            storage_size(0.0_c_double),units_id,display_unit,templates,counts,selection,count_multipatches(collection)
        if(status/=0)return
        call write_project_design(unit,catalog,bindings,status,light_roots)
        if(status/=0)return
        if(file_version>=4)then
            call write_materials(unit,scene%library,status)
            if(status/=0)return
        end if
        if(file_version>=5)then
            call write_light(unit,scene%light,status,file_version)
            if(status/=0)return
        end if
        if(file_version>=lights_version)then
            call write_lights(unit,scene%lights,status,file_version>=shadows_version)
            if(status/=0)return
        end if
        if(file_version>=environment_version)then
            call write_environment(unit,scene%lights,status,scene%radiance)
            if(status/=0)return
        end if
        if(file_version>=6)then
            call write_project_images(unit,scene,file_version,status)
            if(status/=0)return
        end if
        do kind=1,3
            do variant=1,counts(kind)
                present_flag=merge(1,0,single_patch_available(kind,variant,catalog=catalog))
                ! 0 is an empty slot, 1 stores NURBS data, higher values
                ! identify a Core output. Never store two sources of geometry.
                if(allocated(bindings))then
                    if(variant<=size(bindings,2))present_flag=present_flag+bindings(kind,variant)
                end if
                write(unit,iostat=status)present_flag
                if(status/=0)return
                if(present_flag==0)cycle
                name=single_patch_name(kind,variant,catalog=catalog)
                material=scene_patch_appearance(scene,kind,variant)
                call write_text(unit,name,status)
                if(status/=0)return
                if(.not.valid_appearance(kind,material).or..not.valid_links(scene%library,material))then
                    status=1
                    return
                end if
                if(.not.valid_boundary(scene%library,kind,material))then
                    status=1
                    return
                end if
                write(unit,iostat=status)material(:fields),studio_patch_resolution(kind,variant,catalog=catalog)
                if(status/=0)return
                if(present_flag>1)cycle
                call copy_single_patch_geometry(kind,variant,geometry,catalog=catalog)
                status=1
                if(.not.allocated(geometry))return
                call write_patch(unit,kind,geometry,status)
                if(status/=0)return
            end do
        end do
        do index=1,count_multipatches(collection)
            call write_group(unit,collection%groups(index)%definition,status)
            if(status/=0)return
        end do
    end subroutine write_document

    subroutine open_studio_project(path,scene,collection,units_id,display_unit,error,include_templates,catalog,meshes,frames)
        character(*), intent(in) :: path
        type(studio_scene_t), intent(inout) :: scene
        type(multipatch_collection), intent(inout) :: collection
        integer, intent(inout) :: units_id,display_unit
        character(:), allocatable, intent(out) :: error
        logical, intent(inout), optional :: include_templates
        type(studio_patch_catalog), intent(inout), optional :: catalog
        type(studio_mesh_t), allocatable, intent(inout), optional :: meshes(:)
        type(frame_collection),optional,intent(inout) :: frames
        type(project_read_t) :: project

        project%path=path
        call read_project_data(project)
        error=project%error
        if(len(error)>0)return
        call install_studio_project(project,scene,collection,units_id,display_unit,include_templates,catalog,meshes,frames)
    end subroutine open_studio_project

    subroutine read_project_data(project)
        type(project_read_t),intent(inout) :: project
        integer :: unit,status,closed
        type(multipatch_draft),allocatable :: definitions(:)
        character :: extra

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
            if(remaining_file_units(unit)>0)then
                call read_frames(unit,project%frames,status)
                if(status/=0)project%error='Invalid coordinate frame data in project.'
            end if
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
        project%progress=checking_interfaces
        ! Validate the staged geometry before publishing anything on the GUI thread.
        call restore_multipatch_definitions(project%assemblies,definitions,catalog=project%patches,meshes=project%meshes)
        !$omp atomic write
        project%progress=framing_geometry
        call frame_studio_scene(project%scene)
    end subroutine read_project_data

    subroutine install_studio_project(project,scene,collection,units_id,display_unit,include_templates,catalog,meshes,frames)
        type(project_read_t),intent(inout) :: project
        type(studio_scene_t), intent(inout) :: scene
        type(multipatch_collection), intent(inout) :: collection
        integer, intent(inout) :: units_id,display_unit
        logical, intent(inout), optional :: include_templates
        type(studio_patch_catalog), intent(inout), optional :: catalog
        type(studio_mesh_t), allocatable, intent(inout), optional :: meshes(:)
        type(frame_collection),optional,intent(inout) :: frames
        integer :: kind,variant,i,j

        call install_studio_patch_catalog(project%patches,catalog=catalog)
        if(allocated(project%meshes))call rebind_project_meshes(project%meshes,catalog)
        call clear_multipatch_history(collection)
        call move_multipatch_collection(project%assemblies,collection)
        ! Installation assigns fresh revisions to the already validated patches.
        do i=1,count_multipatches(collection)
            associate(entry=>collection%groups(i))
                do j=1,size(entry%revisions)
                    entry%revisions(j)=single_patch_revision(entry%definition%kind,entry%definition%members(j),catalog)
                end do
            end associate
        end do
        if(present(frames))frames=project%frames
        if(present(meshes))call move_alloc(project%meshes,meshes)
        do kind=1,size(project%scene%catalog)
            do variant=1,size(project%scene%catalog(kind)%entries)
                associate(entry=>project%scene%catalog(kind)%entries(variant))
                    if(entry%patch%valid)entry%revision=single_patch_revision(kind,variant,catalog)
                end associate
            end do
        end do
        call clear_material_history(scene)
        call move_studio_scene(project%scene,scene)
        call prepare_texture_anchors(scene,catalog)
        units_id=project%units
        display_unit=project%display
        if(present(include_templates))include_templates=project%templates==1
    end subroutine install_studio_project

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
        integer :: status,index,member,first,n,i,fields
        integer(int64) :: done,total

        error='This file is not a ForCAD Studio project.'
        read(unit,iostat=status)header,file_version,endian,integer_bits,kernel_bits,ui_bits
        if(status/=0)return
        if(header/=signature)return
        error='This ForCAD Studio project version or numeric encoding is unsupported.'
        if(file_version<1.or.file_version>version.or.endian/=endian_marker)return
        if(integer_bits/=storage_size(0).or.kernel_bits/=storage_size(0.0_rk).or.ui_bits/=storage_size(0.0_c_double))return
        error='The project file is incomplete or contains invalid document data.'
        read(unit,iostat=status)units_id,display_unit,templates,counts,selection,groups
        if(status/=0)return
        if(.not.valid_unit_id(units_id).or..not.valid_unit_id(display_unit))return
        if(any(counts<2).or.any(selection<1).or.any(selection>counts))return
        if(templates<0.or.templates>1)return
        if(groups<0)return
        if(sum(int(counts,int64))+5_int64*groups>remaining_file_units(unit)/integer_units)return
        call allocate_studio_patch_catalog(staged,counts,selection,status)
        if(status/=0)return
        fields=fields_by_version(file_version)
        if(file_version>=2)then
            error='Invalid or incomplete project design.'
            call read_project_design(unit,staged,counts,status)
            if(status/=0)return
        end if
        if(file_version>=4)then
            error='Invalid or incomplete material library.'
            call read_materials(unit,scene%library,status)
            if(status/=0)return
        end if
        if(file_version>=5)then
            error='Invalid or incomplete project lighting.'
            call read_light(unit,scene%light,status,file_version)
            if(status/=0)return
        end if
        if(file_version>=lights_version)then
            error='Invalid or incomplete project light sources.'
            call read_lights(unit,scene%lights,status,file_version>=shadows_version)
            if(status/=0)return
        end if
        if(file_version>=environment_version)then
            error='Invalid or incomplete project environment or panorama.'
            call read_environment(unit,scene%lights,status,scene%radiance)
            if(status/=0)return
        end if
        if(file_version>=6)then
            error='Invalid or incomplete project texture, mapping or material detail.'
            call read_project_images(unit,scene,file_version,status)
            if(status/=0)return
            if(.not.anchor_ids_in_range(scene,counts))return
        end if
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
                    call read_patch_record(unit,kind,first+i-1,fields,scene,staged,batch(i),status)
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
                            call stage_studio_patch(staged,kind,first+i-1,record%name,record%geometry,record%resolution,record%error,entry%patch)
                        else
                            call stage_studio_patch(staged,kind,first+i-1,record%name,record%geometry,record%resolution,record%error)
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
            if(.not.studio_patch_is_staged(staged,kind,selection(kind)))return
        end do
        allocate(definitions(groups),stat=status)
        if(status/=0)return
        do index=1,groups
            call read_group(unit,definitions(index),status)
            if(status/=0)return
            associate(group=>definitions(index))
                do member=1,size(group%members)
                    variant=group%members(member)
                    if(.not.studio_patch_is_staged(staged,group%kind,variant))return
                    if(any(group%members(:member-1)==variant))return
                end do
            end associate
        end do
        error=''
    end subroutine read_document

    subroutine read_patch_record(unit,kind,variant,fields,scene,staged,record,status)
        type(studio_patch_catalog),intent(inout) :: staged
        type(studio_native_patch) :: object
        integer,intent(in) :: unit,kind,variant,fields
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
        material(6:7)=-1
        material(8:)=0
        read(unit,iostat=status)material(:fields),record%resolution
        if(status/=0)return
        status=1
        if(.not.valid_appearance(kind,material))return
        if(fields>=8)then
            if(.not.valid_links(scene%library,material))return
            if(.not.valid_boundary(scene%library,kind,material))then
                record%error='Closed transmission requires a whole volume without partial face overrides.'
                return
            end if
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

end module studio_project_file
