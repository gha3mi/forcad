! Project-owned visual materials. A slot is stable for the life of its definition.
! Links use persistent project IDs. Resolved values stay out of the rendering loop.
module studio_materials
    use, intrinsic :: iso_fortran_env, only: int64,file_storage_size
    use forcad_raster, only: raster_light,raster_mapping,raster_texture,projection_uv,projection_uvw,projection_lengths
    use forcad, only: rk
    use forcad_parameters, only: field_input,valid_field_name,sample_field,field_references,rewrite_field
    use studio_textures, only: texture_store,texture_count,intern_texture
    use studio_dimensions, only: studio_design_t
    use studio_project_stream, only: remaining_file_units,integer_units
    use studio_presentation_text, only: integer_text,number_text
    implicit none(type,external)
    private

    type,public :: studio_material
        integer :: rgb(3)=-1,opacity=255,metallic=-1,roughness=-1
    end type

    ! Only referenced Numbers travel with the sampled tile. Names support safe
    ! token rewrites, values distinguish renames from edits that need new pixels.
    type :: material_input
        integer :: parameter=0
        character(256) :: name=''
        real(rk) :: value=0
    end type

    type,public :: material_definition
        character(64) :: name=''
        type(studio_material) :: value
        ! Persistent project Number IDs, in percent. Zero means a literal.
        integer :: bindings(3)=0
        integer :: texture=0
        type(raster_mapping) :: mapping
        ! A shared frame follows a catalog patch, never a group index or display order.
        integer :: anchor(2)=0  ! [kind, patch ID], zero for per-patch or fixed placement
        character(256) :: field=''
        type(material_input),allocatable :: inputs(:)
    end type

    type,public :: material_library
        type(material_definition),allocatable :: items(:)
    end type

    character(*),parameter,public :: material_channels(*)=[character(9)::'opacity','metallic','roughness']
    public :: generate_field,remap_field,clear_field,material_is_driven,resolve_field
    public :: material_slots,material_count,material_id,valid_material_name,same_library,valid_links
    public :: write_materials,read_materials,import_materials,resolve_materials,resolve_definition,append_material
    public :: same_mapping,read_material_maps,write_material_maps,scaled_mapping
    integer,parameter,public :: display_version=13
    public :: has_position,valid_material_fields,material_parameter,same_light,same_output,same_illumination,write_light,read_light

contains

    pure logical function same_light(a,b) result(same)
        type(raster_light),intent(in) :: a,b

        same=a%exposure==b%exposure.and.same_illumination(a,b).and.same_output(a,b)
    end function same_light

    pure logical function same_illumination(a,b) result(same)
        type(raster_light),intent(in) :: a,b

        ! Rescaling a direction can change its normalized components by a few ulps.
        same=a%intensity==b%intensity.and.maxval(abs(a%direction-b%direction))<=8*epsilon(a%exposure).and. &
            (a%point.eqv.b%point).and.all(a%position==b%position).and.a%range==b%range
    end function same_illumination

    pure logical function same_output(a,b) result(same)
        type(raster_light),intent(in) :: a,b

        same=(a%hdr.eqv.b%hdr).and.a%transfer==b%transfer.and.a%compression==b%compression.and. &
            all(a%white_balance==b%white_balance)
    end function same_output

    pure logical function has_position(light)
        type(raster_light),intent(in) :: light

        has_position=light%point.or.any(light%position/=0).or.light%range/=1
    end function

    subroutine write_light(unit,light,status,version)
        integer,intent(in) :: unit
        type(raster_light),intent(in) :: light
        integer,intent(out) :: status
        integer,intent(in) :: version

        status=1
        if(.not.light%valid())return
        if(version<8.and.has_position(light))return
        if(version<display_version.and..not.same_output(light,raster_light()))return
        write(unit,iostat=status)light%exposure,light%intensity,light%direction
        if(status/=0.or.version<8)return
        write(unit,iostat=status)merge(1,0,light%point),light%position,light%range
        if(status/=0.or.version<display_version)return
        write(unit,iostat=status)merge(1,0,light%hdr),light%white_balance,light%compression,light%transfer
        if(status/=0)return
    end subroutine write_light

    subroutine read_light(unit,light,status,version)
        integer,intent(in) :: unit
        type(raster_light),intent(out) :: light
        integer,intent(out) :: status
        integer,intent(in) :: version
        integer :: point,hdr

        read(unit,iostat=status)light%exposure,light%intensity,light%direction
        if(status/=0)return
        if(version>=8)then
            read(unit,iostat=status)point,light%position,light%range
            if(status/=0)return
            status=1
            if(point<0.or.point>1)return
            light%point=point==1
        end if
        if(version>=display_version)then
            read(unit,iostat=status)hdr,light%white_balance,light%compression,light%transfer
            if(status/=0)return
            status=1
            if(hdr<0.or.hdr>1)return
            light%hdr=hdr==1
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
        same=a%projection==b%projection.and.(a%repeat.eqv.b%repeat).and.(a%patch_local.eqv.b%patch_local).and. &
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
        if(original%projection==projection_uv.or.original%projection==projection_uvw)return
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
                if(x%texture/=y%texture.or.x%field/=y%field.or.any(x%anchor/=y%anchor))return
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
            if(allocated(item%inputs))call freeze_field(item)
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

    pure logical function material_is_driven(item)
        type(material_definition),intent(in) :: item
        material_is_driven=any(item%bindings/=0).or.allocated(item%inputs)
    end function

    subroutine clear_field(item)
        type(material_definition),intent(inout) :: item
        item%field=''
        if(allocated(item%inputs))deallocate(item%inputs)
    end subroutine

    ! A UVW field stores the six face tiles in one immutable image. The
    ! existing texture store therefore accounts for all faces as one edit.
    subroutine bake_field(item,text,inputs,textures,error,used)
        type(material_definition),intent(inout) :: item
        character(*),intent(in) :: text
        type(field_input),intent(in) :: inputs(:)
        type(texture_store),intent(inout) :: textures
        character(:),allocatable,intent(out) :: error
        integer,optional,allocatable,intent(out) :: used(:)
        type(raster_texture) :: tile
        integer,parameter :: resolution=256
        logical :: volume

        volume=item%mapping%projection==projection_uvw
        allocate(tile%pixels(merge(6,1,volume)*resolution,resolution))
        call sample_field(text,tile%pixels,error,inputs=inputs,used=used,volume=volume)
        if(len(error)==0)call intern_texture(textures,tile,item%texture,error)
    end subroutine bake_field

    ! Changing domains must not silently turn a project Number named W
    ! into a coordinate or bind an existing W coordinate to a project Number.
    subroutine remap_field(item,textures,error)
        type(material_definition),intent(inout) :: item
        type(texture_store),intent(inout) :: textures
        character(:),allocatable,intent(out) :: error
        type(field_input),allocatable :: inputs(:)
        character(256) :: text

        text=item%field
        call field_arguments(item,inputs)
        call bake_field(item,text,inputs,textures,error)
    end subroutine remap_field

    ! Compile against the available dimensionless Numbers only on a formula edit.
    ! For subsequent updates the persistent IDs avoid scanning all project objects.
    subroutine generate_field(item,text,design,textures,error)
        type(material_definition),intent(inout) :: item
        character(*),intent(in) :: text
        class(studio_design_t),optional,intent(in) :: design
        type(texture_store),intent(inout) :: textures
        character(:),allocatable,intent(out) :: error
        type(field_input),allocatable :: inputs(:)
        integer,allocatable :: ids(:),used(:)
        integer :: i,j,n
        logical :: found

        n=0
        if(present(design))then
            do i=1,design%model%definition_count()
                if(material_parameter(design,i))n=n+1
            end do
        end if
        allocate(inputs(n),ids(n))
        n=0
        if(present(design))then
            do i=1,design%model%definition_count()
                if(.not.material_parameter(design,i))cycle
                inputs(n+1)%name=design%model%name(i)
                if(.not.valid_field_name(inputs(n+1)%name,item%mapping%projection==projection_uvw))cycle
                call design%model%read_parameter(i,inputs(n+1)%value,found)
                if(.not.found)cycle
                n=n+1
                ids(n)=design%persistent_id(i)
            end do
        end if
        call bake_field(item,text,inputs(:n),textures,error,used)
        if(len(error)>0)return
        call clear_field(item)
        item%field=text
        if(size(used)==0)return
        allocate(item%inputs(size(used)))
        do i=1,size(used)
            j=used(i)
            item%inputs(i)=material_input(ids(j),inputs(j)%name,inputs(j)%value)
        end do
    end subroutine

    subroutine field_arguments(item,inputs)
        type(material_definition),intent(in) :: item
        type(field_input),allocatable,intent(out) :: inputs(:)
        integer :: i

        if(.not.allocated(item%inputs))then
            allocate(inputs(0))
            return
        end if
        allocate(inputs(size(item%inputs)))
        do i=1,size(inputs)
            inputs(i)%name=trim(item%inputs(i)%name)
            inputs(i)%value=item%inputs(i)%value
        end do
    end subroutine

    ! Preserve the baked image even if substituting all the literals would
    ! exceed the expression length limit in the destination project.
    subroutine freeze_field(item)
        type(material_definition),intent(inout) :: item
        type(field_input),allocatable :: inputs(:)
        character(256),allocatable :: literals(:)
        character(:),allocatable :: text,error
        integer :: i

        call field_arguments(item,inputs)
        allocate(literals(size(inputs)))
        do i=1,size(inputs)
            literals(i)='('//number_text(inputs(i)%value)//')'
        end do
        call rewrite_field(item%field,inputs,literals,text,error,volume=item%mapping%projection==projection_uvw)
        call clear_field(item)
        if(len(error)==0)item%field=text
    end subroutine

    ! A project read/write validates the expression and links only. During an
    ! edit, return whether the caller needs to regenerate the shared tile.
    subroutine resolve_field(item,design,error,resample,changed)
        type(material_definition),intent(inout) :: item
        class(studio_design_t),optional,intent(in) :: design
        character(:),allocatable,intent(out) :: error
        logical,optional,intent(out) :: resample
        logical,optional,intent(inout) :: changed
        type(field_input),allocatable :: inputs(:)
        character(256),allocatable :: names(:)
        character(:),allocatable :: text,name
        integer,allocatable :: used(:)
        integer :: i,handle
        real(rk) :: value
        logical :: found,volume,edited

        error=''
        if(present(resample))resample=.false.
        volume=item%mapping%projection==projection_uvw
        if(.not.allocated(item%inputs))then
            if(.not.present(resample).and.item%field/='')then
                call field_references(item%field,[field_input::],used,error,volume=volume)
            end if
            return
        end if
        edited=.false.
        do i=1,size(item%inputs)
            associate(link=>item%inputs(i))
                error='Material “'//trim(item%name)//'” needs a project Number for '//trim(link%name)//'.'
                if(.not.present(design))return
                handle=design%local_handle(link%parameter)
                if(.not.material_parameter(design,handle))return
                call design%model%read_parameter(handle,value,found)
                if(.not.found)return
                name=design%model%name(handle)
                if(name/=link%name)then
                    if(.not.present(resample))return
                    if(.not.valid_field_name(name,volume).or.len(name)>len(link%name))then
                        error='Choose a field parameter name other than u, v or pi, up to 256 characters.'
                        if(volume)error='Choose a field parameter name other than u, v, w or pi, up to 256 characters.'
                        return
                    end if
                    if(.not.allocated(names))allocate(names,source=item%inputs%name)
                    names(i)=name
                end if
                if(value/=link%value)then
                    if(.not.present(resample))return
                    link%value=value
                    edited=.true.
                end if
            end associate
        end do
        error=''
        if(.not.present(resample))then
            call field_arguments(item,inputs)
            call field_references(item%field,inputs,used,error,volume=volume)
            if(len(error)>0)return
            if(size(used)/=size(inputs))error='Invalid parameter links in a material field.'
            return
        end if
        if(.not.edited.and..not.allocated(names))return
        if(allocated(names))then
            call field_arguments(item,inputs)
            call rewrite_field(item%field,inputs,names,text,error,volume=volume)
            if(len(error)>0)return
            item%field=text
            item%inputs%name=names
        end if
        resample=edited
        if(present(changed))changed=.true.
    end subroutine

    ! A different placement, color or anchor can use the same normalized
    ! field. Equal old pixels alone do not imply equal new pixels.
    pure logical function same_field(a,b) result(same)
        type(material_definition),intent(in) :: a,b

        same=.false.
        if(a%field/=b%field)return
        if((a%mapping%projection==projection_uvw).neqv.(b%mapping%projection==projection_uvw))return
        if(size(a%inputs)/=size(b%inputs))return
        same=all(a%inputs%parameter==b%inputs%parameter).and.all(a%inputs%name==b%inputs%name).and. &
            all(a%inputs%value==b%inputs%value)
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

    subroutine resolve_materials(library,design,error,textures,changed,validate)
        logical,optional,intent(in) :: validate
        type(texture_store),optional,intent(inout) :: textures
        logical,optional,intent(out) :: changed
        type(material_library),intent(inout) :: library
        class(studio_design_t),optional,intent(in) :: design
        character(:),allocatable,intent(out) :: error
        integer,allocatable :: sampled(:)
        integer :: i,source,prior
        logical :: check_fields,resample
        error=''
        ! A paired history entry already holds the exact field and image.
        check_fields=present(textures)
        if(present(validate))check_fields=check_fields.or.validate
        if(present(changed))changed=.false.
        do i=1,material_slots(library)
            if(check_fields.and.library%items(i)%field/='')then
                resample=.false.
                if(present(textures))then
                    call resolve_field(library%items(i),design,error,resample,changed)
                else
                    call resolve_field(library%items(i),design,error)
                end if
                if(len(error)>0)return
                if(resample)then
                    ! Index only the tiles regenerated in this edit. No persistent cache.
                    if(.not.allocated(sampled))allocate(sampled(texture_count(textures)),source=0)
                    source=library%items(i)%texture
                    prior=0
                    if(source>0.and.source<=size(sampled))then
                        prior=sampled(source)
                        sampled(source)=i
                    end if
                    if(prior>0)then
                        if(.not.same_field(library%items(i),library%items(prior)))prior=0
                    end if
                    if(prior>0)then
                        library%items(i)%texture=library%items(prior)%texture
                    else
                        call remap_field(library%items(i),textures,error)
                        if(len(error)>0)return
                    end if
                end if
            end if
            if(all(library%items(i)%bindings==0))cycle
            call resolve_definition(library%items(i),design,error)
            if(len(error)>0)return
        end do
    end subroutine

    pure logical function valid_definition(item) result(ok)
        type(material_definition),intent(in) :: item
        ok=.false.
        if(allocated(item%inputs).and.item%field=='')return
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
    subroutine write_material_maps(unit,library,status,version,ids)
        integer,intent(in) :: unit
        type(material_library),intent(in) :: library
        integer,intent(out) :: status
        integer,intent(in) :: version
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
                if(any(library%items(i)%anchor/=0))then
                    status=1
                    if(version<12.or..not.m%patch_local)return
                    if(.not.valid_anchor(library%items(i)%anchor))return
                end if
                if(version<11.and.m%patch_local)then
                    status=1
                    return
                end if
                write(unit,iostat=status)m%projection,merge(1,0,m%repeat),m%scale,m%offset,m%rotation,m%origin,m%x,m%y
                if(status==0.and.version>=11)write(unit,iostat=status)merge(1,0,m%patch_local)
                if(status==0.and.version>=12.and.m%patch_local)write(unit,iostat=status)library%items(i)%anchor
            end associate
            if(status/=0)return
            if(version<8)cycle
            n=len_trim(library%items(i)%field)
            write(unit,iostat=status)n,library%items(i)%field(:n)
            if(status/=0)return
            if(version<9.or.n==0)cycle
            if(allocated(library%items(i)%inputs))then
                write(unit,iostat=status)size(library%items(i)%inputs),library%items(i)%inputs
            else
                write(unit,iostat=status)0
            end if
            if(status/=0)return
        end do
    end subroutine write_material_maps

    pure logical function valid_anchor(anchor) result(ok)
        integer,intent(in) :: anchor(2)
        ok=all(anchor==0).or.(anchor(1)>=2.and.anchor(1)<=3.and.anchor(2)>0)
    end function

    subroutine read_material_maps(unit,library,status,version)
        integer,intent(in) :: unit
        type(material_library),intent(inout) :: library
        integer,intent(out) :: status
        integer,intent(in) :: version
        integer :: i,id,wrap,n,j,attachment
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
                attachment=0
                if(version>=11)then
                    read(unit,iostat=status)attachment
                    if(status/=0)return
                    status=1
                    if(attachment<0.or.attachment>1)return
                end if
                m%patch_local=attachment==1
                if(.not.m%valid())return
                if(version>=12.and.m%patch_local)then
                    read(unit,iostat=status)library%items(i)%anchor
                    if(status/=0)return
                    status=1
                    if(.not.valid_anchor(library%items(i)%anchor))return
                end if
                if(m%projection==projection_uvw.and.version<10)return
            end associate
            library%items(i)%texture=id
            status=0
            if(version<8)cycle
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
            if(version<9)cycle
            read(unit,iostat=status)j
            if(status/=0)return
            if(j==0)cycle
            status=1
            if(j<0.or.j>(n+1)/2)return
            allocate(library%items(i)%inputs(j))
            read(unit,iostat=status)library%items(i)%inputs
            if(status/=0)return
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
