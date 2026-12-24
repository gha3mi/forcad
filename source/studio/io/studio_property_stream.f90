module studio_property_stream
    use, intrinsic :: iso_fortran_env, only: int64
    use forcad_raster, only: raster_light
    use studio_coordinate_frames, only: frame_collection,write_frames,read_frames
    use studio_history_storage, only: history_blob,create_history_blob,open_history_blob,release_history_blob
    use studio_project_stream, only: remaining_file_units,integer_units
    use studio_units, only: valid_unit_id
    use studio_lights, only: light_set,read_lights,write_lights,environment_image,read_environment,write_environment
    use studio_materials, only: material_library,read_materials,write_materials,read_light,write_light,display_version, &
        read_material_maps,write_material_maps,mapping_version
    implicit none(type, external)
    private
    public :: studio_property_values,save_property_history,load_property_history,valid_appearance

    ! Visibility, RGB, opacity, finish, assignment and six optional volume faces.
    integer,parameter,public :: appearance_fields=14,patch_fields=2+appearance_fields

    type :: studio_property_values
        type(frame_collection),allocatable :: frames
        type(material_library),allocatable :: library
        type(raster_light),allocatable :: light
        type(light_set),allocatable :: lights
        type(environment_image),allocatable :: radiance
        integer :: units(2)=-1
        integer, allocatable :: patches(:,:),meshes(:,:)
    end type studio_property_values

contains

    logical function save_property_history(values,blob,project,image) result(saved)
        type(studio_property_values), intent(in) :: values
        type(history_blob), intent(out) :: blob
        character(*), intent(in), optional :: project
        type(environment_image),intent(in),optional :: image
        integer :: unit,status,closed,np,nm

        np=0
        nm=0
        if(allocated(values%patches))np=size(values%patches,2)
        if(allocated(values%meshes))nm=size(values%meshes,2)
        call create_history_blob(blob,unit,status,project)
        saved=.false.
        if(status/=0)return
        write(unit,iostat=status)values%units,np,nm,allocated(values%library),allocated(values%light),allocated(values%lights)
        if(status==0.and.np>0)write(unit,iostat=status)values%patches
        if(status==0.and.nm>0)write(unit,iostat=status)values%meshes
        if(status==0.and.allocated(values%library))then
            call write_materials(unit,values%library,status)
            if(status==0)call write_material_maps(unit,values%library,status,version=mapping_version)
        end if
        if(status==0.and.allocated(values%light))call write_light(unit,values%light,status,display_version)
        if(status==0.and.allocated(values%lights))then
            call write_lights(unit,values%lights,status,.true.)
            if(status==0)write(unit,iostat=status)present(image)
            if(status==0)call write_environment(unit,values%lights,status,image)
        end if
        if(status==0.and.allocated(values%frames))call write_frames(unit,values%frames,status)
        close(unit,iostat=closed)
        saved=status==0.and.closed==0
        if(.not.saved)call release_history_blob(blob)
    end function save_property_history

    logical function load_property_history(blob,values) result(loaded)
        type(history_blob), intent(in) :: blob
        type(studio_property_values), intent(out) :: values
        integer :: unit,status,closed,np,nm

        logical :: has_library,has_light,has_lights,has_image

        call open_history_blob(blob,unit,status)
        loaded=.false.
        if(status/=0)return
        np=0
        nm=0
        read(unit,iostat=status)values%units,np,nm,has_library,has_light,has_lights
        if(status==0)then
            if(min(np,nm)<0.or.patch_fields*int(np,int64)+2_int64*nm>remaining_file_units(unit)/integer_units)status=1
        end if
        if(status==0)allocate(values%patches(patch_fields,np),stat=status)
        if(status==0)allocate(values%meshes(2,nm),stat=status)
        if(status==0.and.np>0)read(unit,iostat=status)values%patches
        if(status==0.and.nm>0)read(unit,iostat=status)values%meshes
        if(status==0)then
            if(has_library)then
                allocate(values%library)
                call read_materials(unit,values%library,status)
                if(status==0)call read_material_maps(unit,values%library,status,version=mapping_version)
            end if
        end if
        if(status==0)then
            if(has_light)then
                allocate(values%light)
                call read_light(unit,values%light,status,display_version)
            end if
        end if
        if(status==0)then
            if(has_lights)then
                allocate(values%lights)
                call read_lights(unit,values%lights,status,.true.)
                if(status==0)read(unit,iostat=status)has_image
                if(status==0)then
                    if(has_image)allocate(values%radiance)
                    call read_environment(unit,values%lights,status,values%radiance)
                end if
            end if
        end if
        if(status==0.and.remaining_file_units(unit)>0)then
            allocate(values%frames)
            call read_frames(unit,values%frames,status)
            if(remaining_file_units(unit)/=0)status=1
        end if
        close(unit,iostat=closed)
        if(status/=0.or.closed/=0)return
        loaded=valid_values(values)
    end function load_property_history

    pure logical function valid_appearance(kind,fields) result(valid)
        integer,intent(in) :: kind,fields(appearance_fields)

        valid=.false.
        if(fields(1)<0.or.fields(1)>1.or.fields(5)<0.or.fields(5)>255)return
        if(any(fields(2:4)>255).or.(any(fields(2:4)<0).and..not.all(fields(2:4)==-1)))return
        if(any(fields(8:)<0))return
        if(kind==1.and.(any(fields(6:7)/=-1).or.fields(8)/=0))return
        if(kind/=3.and.any(fields(9:)/=0))return
        if(any(fields(6:7)<-1).or.any(fields(6:7)>100))return
        valid=.true.
    end function valid_appearance

    logical function valid_values(values) result(valid)
        type(studio_property_values), intent(in) :: values
        integer :: i

        valid=.false.
        if(.not.all(values%units==-1))then
            if(.not.valid_unit_id(values%units(1)).or..not.valid_unit_id(values%units(2)))return
        end if
        if(any(values%patches(1,:)<1).or.any(values%patches(1,:)>3).or.any(values%patches(2,:)<1))return
        do i=1,size(values%patches,2)
            if(.not.valid_appearance(values%patches(1,i),values%patches(3:,i)))return
        end do
        if(any(values%meshes(1,:)<1).or.any(values%meshes(2,:)<0).or.any(values%meshes(2,:)>1))return
        valid=.true.
    end function valid_values

end module studio_property_stream
