! Project-owned visual materials. A slot is stable for the life of its definition.
! Links use persistent project IDs. Resolved values stay out of the rendering loop.
module studio_materials
    use, intrinsic :: iso_fortran_env, only: int64,file_storage_size
    use forcad_raster, only: raster_light,raster_mapping,projection_uv,projection_lengths
    use forcad, only: rk
    use studio_dimensions, only: studio_design_t
    use studio_project_stream, only: remaining_file_units,integer_units
    use studio_presentation_text, only: integer_text
    implicit none(type,external)
    private

    type,public :: studio_material
        integer :: rgb(3)=-1,opacity=255,metallic=-1,roughness=-1
    end type

    type,public :: material_definition
        character(64) :: name=''
        type(studio_material) :: value
        ! Persistent project Number IDs, in percent. Zero means a literal.
        integer :: bindings(3)=0
        integer :: texture=0
        type(raster_mapping) :: mapping
        character(256) :: field=''  ! Recipe for the linked image. Never interpreted while loading or drawing.
    end type

    type,public :: material_library
        type(material_definition),allocatable :: items(:)
    end type

    character(*),parameter,public :: material_channels(*)=[character(9)::'opacity','metallic','roughness']
    public :: material_slots,material_count,material_id,valid_material_name,same_library,valid_links
    public :: write_materials,read_materials,import_materials,resolve_materials,resolve_definition,append_material
    public :: same_mapping,read_material_maps,write_material_maps,scaled_mapping
    public :: has_position,valid_material_fields,material_parameter,same_light,write_light,read_light

contains

    pure logical function same_light(a,b) result(same)
        type(raster_light),intent(in) :: a,b

        ! Rescaling a direction can change its normalized components by a few ulps.
        same=abs(a%exposure-b%exposure)<=0.and.abs(a%intensity-b%intensity)<=0.and. &
            maxval(abs(a%direction-b%direction))<=8*epsilon(a%exposure).and.(a%point.eqv.b%point).and. &
            all(a%position==b%position).and.a%range==b%range
    end function same_light

    pure logical function has_position(light)
        type(raster_light),intent(in) :: light

        has_position=light%point.or.any(light%position/=0).or.light%range/=1
    end function

    subroutine write_light(unit,light,status,extended)
        integer,intent(in) :: unit
        type(raster_light),intent(in) :: light
        integer,intent(out) :: status
        logical,intent(in) :: extended

        status=1
        if(.not.light%valid())return
        if(.not.extended.and.has_position(light))return
        write(unit,iostat=status)light%exposure,light%intensity,light%direction
        if(status/=0.or..not.extended)return
        write(unit,iostat=status)merge(1,0,light%point),light%position,light%range
        if(status/=0)return
    end subroutine write_light

    subroutine read_light(unit,light,status,extended)
        integer,intent(in) :: unit
        type(raster_light),intent(out) :: light
        integer,intent(out) :: status
        logical,intent(in) :: extended
        integer :: point

        read(unit,iostat=status)light%exposure,light%intensity,light%direction
        if(status/=0)return
        if(extended)then
            read(unit,iostat=status)point,light%position,light%range
            if(status/=0)return
            status=1
            if(point<0.or.point>1)return
            light%point=point==1
        end if
        status=merge(0,1,light%valid())
    end subroutine read_light

    pure integer function material_slots(library) result(n)
        type(material_library),intent(in) :: library
        n=0
        if(allocated(library%items))n=size(library%items)
    end function

    pure integer function material_count(library) result(n)
        type(material_library),intent(in) :: library
        n=0
        if(allocated(library%items))n=count(library%items%name/='')
    end function

    pure integer function material_id(library,name) result(id)
        type(material_library),intent(in) :: library
        character(*),intent(in) :: name
        integer :: i
        id=0
        if(name=='')return
        do i=1,material_slots(library)
            if(library%items(i)%name/=name)cycle
            id=i
            return
        end do
    end function

    pure logical function valid_material_name(name) result(ok)
        character(*),intent(in) :: name
        type(material_definition) :: item
        integer :: i
        ok=.false.
        if(len_trim(name)==0.or.len_trim(name)>len(item%name))return
        if(name(1:1)==' ')return
        do i=1,len_trim(name)
            if(iachar(name(i:i))<32.or.iachar(name(i:i))==127)return
        end do
        ok=.true.
    end function

    pure logical function valid_material_fields(rgb,opacity,metallic,roughness) result(ok)
        integer,intent(in) :: rgb(3),opacity,metallic,roughness
        ok=all(rgb>=0.and.rgb<=255).and.opacity>=0.and.opacity<=255.and. &
            metallic>=-1.and.metallic<=100.and.roughness>=-1.and.roughness<=100
    end function

    pure logical function valid_links(library,fields) result(ok)
        type(material_library),intent(in) :: library
        integer,intent(in) :: fields(:)
        integer :: i,id
        ok=.false.
        do i=8,size(fields)
            id=fields(i)
            if(id==0)cycle
            if(id<1.or.id>material_slots(library))return
            if(library%items(id)%name=='')return
        end do
        ok=.true.
    end function

    pure logical function same_mapping(a,b) result(same)
        type(raster_mapping),intent(in) :: a,b
        same=a%projection==b%projection.and.(a%repeat.eqv.b%repeat).and. &
            all(abs(a%scale-b%scale)<=0).and.all(abs(a%offset-b%offset)<=0).and.abs(a%rotation-b%rotation)<=0
        if(same.and.a%projection/=projection_uv)same=all(abs(a%origin-b%origin)<=0).and.all(abs(a%x-b%x)<=0).and.all(abs(a%y-b%y)<=0)
    end function same_mapping

    ! A cylindrical tile mixes turns and model lengths. Angular and normalized axes
    ! must survive a paste between documents with different units unchanged.
    pure function scaled_mapping(original,scale) result(mapping)
        use, intrinsic :: iso_fortran_env, only: real64
        type(raster_mapping),intent(in) :: original
        real(real64),intent(in) :: scale
        type(raster_mapping) :: mapping

        mapping=original
        if(original%projection==projection_uv)return
        mapping%origin=original%origin*scale
        where(projection_lengths(original%projection))mapping%scale=original%scale*scale
    end function scaled_mapping

    pure logical function same_library(a,b) result(same)
        type(material_library),intent(in) :: a,b
        integer :: i
        same=.false.
        if(material_count(a)/=material_count(b))return
        do i=1,min(material_slots(a),material_slots(b))
            associate(x=>a%items(i),y=>b%items(i))
                if(x%name/=y%name.or.any(x%bindings/=y%bindings))return
                if(x%texture/=y%texture.or.x%field/=y%field)return
                if(x%texture>0)then
                    if(.not.same_mapping(x%mapping,y%mapping))return
                end if
                if(any(x%value%rgb/=y%value%rgb).or.x%value%opacity/=y%value%opacity)return
                if(x%value%metallic/=y%value%metallic.or.x%value%roughness/=y%value%roughness)return
            end associate
        end do
        same=.true.
    end function

    subroutine append_material(library,item)
        type(material_library),intent(inout) :: library
        type(material_definition),intent(in) :: item
        if(.not.allocated(library%items))allocate(library%items(0))
        library%items=[library%items,item]
    end subroutine

    ! Build a single old-to-new map. Imported definitions do not reference the
    ! source parameter graph, even if a destination parameter has the same ID.
    subroutine import_materials(destination,source,used,ids,texture_ids,scale)
        use, intrinsic :: iso_fortran_env, only: real64
        integer,intent(in) :: texture_ids(:)
        real(real64),intent(in) :: scale
        type(material_library),intent(inout) :: destination
        type(material_library),intent(in) :: source
        logical,intent(in) :: used(:)
        integer,allocatable,intent(out) :: ids(:)
        type(material_definition) :: item
        character(:),allocatable :: suffix
        integer :: i,serial
        allocate(ids(size(used)),source=0)
        do i=1,size(used)
            if(.not.used(i))cycle
            item=source%items(i)
            item%bindings=0
            if(item%texture>0)then
                item%texture=texture_ids(item%texture)
                item%mapping=scaled_mapping(item%mapping,scale)
            end if
            serial=1
            do while(material_id(destination,item%name)>0)
                serial=serial+1
                suffix=' ('//integer_text(serial)//')'
                item%name=trim(source%items(i)%name(:len(item%name)-len(suffix)))//suffix
            end do
            call append_material(destination,item)
            ids(i)=material_slots(destination)
        end do
    end subroutine

    logical function material_parameter(design,handle) result(ok)
        type(studio_design_t),intent(in) :: design
        integer,intent(in) :: handle
        ok=.false.
        if(handle<1.or.handle>design%model%definition_count())return
        associate(link=>design%links(handle))
            ok=link%kind==0.and.link%independent.and.link%number
        end associate
    end function

    subroutine resolve_definition(item,design,error)
        type(material_definition),intent(inout) :: item
        class(studio_design_t),optional,intent(in) :: design
        character(:),allocatable,intent(out) :: error
        real(rk) :: value
        integer :: i,handle,powers(2)
        logical :: found

        error=''
        do i=1,size(item%bindings)
            if(item%bindings(i)==0)cycle
            error='Material “'//trim(item%name)//'” needs a project Number parameter for '//trim(material_channels(i))//'.'
            if(.not.present(design))return
            handle=design%local_handle(item%bindings(i))
            if(.not.material_parameter(design,handle))return
            call design%model%read_parameter(handle,value,found,powers)
            if(.not.found.or.any(powers/=0))return
            if(.not.(value>=0.and.value<=100))then
                error='Material “'//trim(item%name)//'” requires '//trim(material_channels(i))//' between 0 and 100%.'
                return
            end if
            select case(i)
            case(1)
                item%value%opacity=nint(value*255/100)
            case(2)
                item%value%metallic=nint(value)
            case default
                item%value%roughness=nint(value)
            end select
            error=''
        end do
    end subroutine

    subroutine resolve_materials(library,design,error)
        type(material_library),intent(inout) :: library
        class(studio_design_t),optional,intent(in) :: design
        character(:),allocatable,intent(out) :: error
        integer :: i
        error=''
        do i=1,material_slots(library)
            if(all(library%items(i)%bindings==0))cycle
            call resolve_definition(library%items(i),design,error)
            if(len(error)>0)return
        end do
    end subroutine

    pure logical function valid_definition(item) result(ok)
        type(material_definition),intent(in) :: item
        ok=all(item%bindings==0).and.item%texture==0.and.item%field==''
        if(item%name=='')return
        ok=.false.
        if(item%texture<0.or.(item%texture==0.and.item%field/=''))return
        if(item%texture>0)then
            if(.not.item%mapping%valid())return
        end if
        ok=valid_material_name(item%name).and.all(item%bindings>=0).and. &
            valid_material_fields(item%value%rgb,item%value%opacity,item%value%metallic,item%value%roughness)
    end function

    ! History keeps stable image IDs. Project files compact the referenced images on save.
    subroutine write_material_maps(unit,library,status,extended,ids)
        integer,intent(in) :: unit
        type(material_library),intent(in) :: library
        integer,intent(out) :: status
        logical,intent(in) :: extended
        integer,optional,intent(in) :: ids(:)
        integer :: i,id,n
        status=0
        do i=1,material_slots(library)
            id=library%items(i)%texture
            if(id>0.and.present(ids))then
                status=1
                if(id>size(ids))return
                id=ids(id)
                if(id<=0)return
            end if
            write(unit,iostat=status)id
            if(status/=0)return
            if(id==0)cycle
            associate(m=>library%items(i)%mapping)
                write(unit,iostat=status)m%projection,merge(1,0,m%repeat),m%scale,m%offset,m%rotation,m%origin,m%x,m%y
            end associate
            if(status/=0)return
            if(.not.extended)cycle
            n=len_trim(library%items(i)%field)
            write(unit,iostat=status)n,library%items(i)%field(:n)
            if(status/=0)return
        end do
    end subroutine write_material_maps

    subroutine read_material_maps(unit,library,status,extended)
        integer,intent(in) :: unit
        type(material_library),intent(inout) :: library
        integer,intent(out) :: status
        logical,intent(in) :: extended
        integer :: i,id,wrap,n,j
        status=0
        do i=1,material_slots(library)
            read(unit,iostat=status)id
            if(status/=0)return
            if(id==0)cycle
            status=1
            if(id<0.or.library%items(i)%name=='')return
            associate(m=>library%items(i)%mapping)
                read(unit,iostat=status)m%projection,wrap,m%scale,m%offset,m%rotation,m%origin,m%x,m%y
                if(status/=0)return
                status=1
                if(wrap<0.or.wrap>1)return
                m%repeat=wrap==1
                if(.not.m%valid())return
            end associate
            library%items(i)%texture=id
            status=0
            if(.not.extended)cycle
            read(unit,iostat=status)n
            if(status/=0)return
            if(n==0)cycle
            status=1
            associate(text=>library%items(i)%field)
                if(n<1.or.n>len(text))return
                read(unit,iostat=status)text(:n)
                if(status/=0)return
                status=1
                if(len_trim(text)/=n)return
                do j=1,n
                    if(text(j:j)==achar(9))cycle
                    if(iachar(text(j:j))<32.or.iachar(text(j:j))>126)return
                end do
            end associate
            status=0
        end do
    end subroutine read_material_maps

    ! Check the fixed record size before allocating, independent of derived-type padding.
    subroutine write_materials(unit,library,status)
        integer,intent(in) :: unit
        type(material_library),intent(in) :: library
        integer,intent(out) :: status
        integer :: i
        write(unit,iostat=status)material_slots(library)
        if(status/=0)return
        do i=1,material_slots(library)
            associate(item=>library%items(i))
                if(.not.valid_definition(item))then
                    status=1
                    return
                end if
                write(unit,iostat=status)item%name,item%value%rgb,item%value%opacity,item%value%metallic, &
                    item%value%roughness,item%bindings
            end associate
            if(status/=0)return
        end do
    end subroutine

    subroutine read_materials(unit,library,status)
        integer,intent(in) :: unit
        type(material_library),intent(out) :: library
        integer,intent(out) :: status
        type(material_definition) :: item
        integer :: i,n
        integer,parameter :: record_units=storage_size(item%name)/file_storage_size+9*integer_units

        read(unit,iostat=status)n
        if(status/=0)return
        status=1
        if(n<0.or.int(n,int64)*record_units>remaining_file_units(unit))return
        allocate(library%items(n),stat=status)
        if(status/=0)return
        do i=1,n
            read(unit,iostat=status)item%name,item%value%rgb,item%value%opacity,item%value%metallic,item%value%roughness,item%bindings
            if(status/=0)return
            status=1
            if(.not.valid_definition(item))return
            if(item%name/='')then
                if(any(library%items(:i-1)%name==item%name))return
                library%items(i)=item
            end if
            status=0
        end do
    end subroutine
end module studio_materials
