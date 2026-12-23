! Project-owned visual materials. A slot is stable for the life of its definition.
! Links use persistent project IDs. Resolved values stay out of the rendering loop.
module studio_materials
    use, intrinsic :: iso_fortran_env, only: int64,file_storage_size,dp=>real64
    use forcad_texture, only: valid_uvw_extent,surface_detail,same_detail,max_ray_depth
    use forcad_raster, only: raster_light,raster_mapping,raster_texture,projection_uv,projection_uvw,projection_lengths
    use forcad, only: rk
    use forcad_parameters, only: field_input,valid_field_name,sample_field,field_references,rewrite_field
    use studio_textures, only: texture_store,texture_count,texture_dimensions,intern_texture,filter_data_maps
    use studio_dimensions, only: studio_design_t
    use studio_units, only: display_length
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

    ! Links and literals use the same editor units. Tile units depend on projection.
    character(*),parameter,public :: material_channels(*)=[character(19)::'opacity','metallic','roughness', &
        'specular','anisotropy','clearcoat','roughness_scale','metallic_scale','opacity_scale','emission_scale', &
        'height_scale','normal_scale','reflection','transmission','ior','absorption_distance','tint_red','tint_green','tint_blue']
    character(*),parameter,public :: linked_channels(*)=[character(19)::material_channels, &
        'tile_u','tile_v','offset_u','offset_v','rotation']
    integer,parameter,public :: first_mapping=size(material_channels)+1
    integer,parameter :: detail_count=size(material_channels)-3
    integer,parameter,public :: distance_channel=16

    ! A partial edit leaves unspecified channels and their links alone.
    type,public :: material_detail_edit
        integer :: channel(6)=-1,albedo=-1
        real(dp) :: strength(6)=-1,specular=-1,anisotropy=-1,clearcoat=-1
        real(dp) :: reflection=-1,transmission=-1,ior=-1,absorption_distance=-1,tint(3)=-1
        integer :: boundary=-1,ray_depth=-1
    end type

    type,public :: material_definition
        character(64) :: name=''
        type(studio_material) :: value
        type(surface_detail) :: detail
        ! Persistent project parameter IDs. Zero means a literal.
        integer :: bindings(size(linked_channels))=0
        integer :: texture=0
        type(raster_mapping) :: mapping
        ! A shared frame follows a catalog patch, never a group index or display order.
        integer :: anchor(2)=0  ! [kind, patch ID], zero for per-patch or fixed placement
        character(256) :: field=''
        logical :: encoded_field=.false. ! Baked field whose frozen recipe exceeded the expression limit.
        type(material_input),allocatable :: inputs(:)
    end type

    type,public :: material_library
        type(material_definition),allocatable :: items(:)
    end type

    public :: uses_detail,detail_values,set_detail_value,has_detail_edit,apply_detail,refresh_data_maps
    public :: field_resolution,generate_field,remap_field,clear_field,material_is_driven,resolve_field
    public :: material_slots,material_count,material_id,valid_material_name,same_library,valid_links
    public :: write_materials,read_materials,import_materials,resolve_materials,resolve_definition,append_material
    public :: same_mapping,read_material_maps,write_material_maps,scaled_mapping
    integer,parameter,public :: display_version=13,detail_version=17,optics_version=18,mapping_version=19
    public :: uses_optics,closed_transmission,valid_boundary
    public :: has_position,valid_material_fields,material_parameter,material_quantity,same_light,same_output,same_illumination,write_light,read_light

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

    ! Imported channel data needs linear filtering. A field already stores
    ! its samples with the color encoding and can share the original levels.
    subroutine refresh_data_maps(library,store)
        type(material_library),intent(in) :: library
        type(texture_store),intent(inout) :: store
        integer,allocatable :: ids(:)
        integer :: i,n

        if(texture_count(store)==0)return
        allocate(ids(material_slots(library)))
        n=0
        do i=1,size(ids)
            associate(item=>library%items(i))
                if(item%texture<=0.or.item%field/=''.or.item%encoded_field.or.all(item%detail%channel==0))cycle
                n=n+1
                ids(n)=item%texture
            end associate
        end do
        call filter_data_maps(store,ids(:n))
    end subroutine

    pure logical function uses_detail(item)
        type(material_definition),intent(in) :: item

        ! Disabled channels can still have authored strengths and Number links.
        uses_detail=any(item%bindings(4:first_mapping-1)/=0).or..not.same_detail(item%detail,surface_detail())
    end function

    pure logical function uses_optics(item)
        type(material_definition),intent(in) :: item
        type(surface_detail),parameter :: defaults=surface_detail()

        ! Preserve dormant choices and links even when both ray weights are zero.
        associate(d=>item%detail)
            uses_optics=any(item%bindings(13:first_mapping-1)/=0).or.d%rays().or.d%ior/=defaults%ior.or. &
                d%absorption_distance/=defaults%absorption_distance.or.any(d%tint/=defaults%tint).or. &
                d%boundary/=defaults%boundary.or.d%ray_depth/=defaults%ray_depth
        end associate
    end function

    pure function detail_values(detail) result(values)
        type(surface_detail),intent(in) :: detail
        real(dp) :: values(detail_count)

        values=[100*detail%specular,100*detail%anisotropy,100*detail%clearcoat,detail%strength, &
            100*detail%reflection,100*detail%transmission,detail%ior,detail%absorption_distance,100*detail%tint]
    end function

    pure logical function valid_channel(index,value) result(valid)
        integer,intent(in) :: index
        real(dp),intent(in) :: value

        select case(index)
        case(15)
            valid=value>=1.and.value<=4
        case(distance_channel)
            valid=value>=0.and.value<=1.0e12_dp
        case default
            valid=value>=0.and.value<=100
        end select
    end function

    pure subroutine set_detail_value(edit,index,value)
        type(material_detail_edit),intent(inout) :: edit
        integer,intent(in) :: index
        real(dp),intent(in) :: value
        real(dp) :: amount

        ! Keep invalid inputs distinct from the sentinel for omitted fields.
        amount=merge(value,-2.0_dp,valid_channel(index+3,value))
        select case(index)
        case(1)
            edit%specular=amount/100
        case(2)
            edit%anisotropy=amount/100
        case(3)
            edit%clearcoat=amount/100
        case(4:9)
            edit%strength(index-3)=amount
        case(10)
            edit%reflection=amount/100
        case(11)
            edit%transmission=amount/100
        case(12)
            edit%ior=amount
        case(13)
            edit%absorption_distance=amount
        case default
            if(index>=14.and.index<=16)edit%tint(index-13)=amount/100
        end select
    end subroutine

    pure function detail_literals(edit) result(literal)
        type(material_detail_edit),intent(in) :: edit
        logical :: literal(detail_count)

        literal=[edit%specular,edit%anisotropy,edit%clearcoat,edit%strength,edit%reflection,edit%transmission, &
            edit%ior,edit%absorption_distance,edit%tint]/=-1
    end function

    pure logical function has_detail_edit(edit)
        type(material_detail_edit),intent(in) :: edit

        has_detail_edit=any(detail_literals(edit)).or.any(edit%channel/=-1).or.edit%albedo/=-1.or. &
            edit%boundary/=-1.or.edit%ray_depth/=-1
    end function

    pure subroutine update_detail(next,edit,literal)
        type(surface_detail),intent(inout) :: next
        type(material_detail_edit),intent(in) :: edit
        logical,intent(in) :: literal(detail_count)

        if(literal(1))next%specular=edit%specular
        if(literal(2))next%anisotropy=edit%anisotropy
        if(literal(3))next%clearcoat=edit%clearcoat
        where(literal(4:9))next%strength=edit%strength
        if(literal(10))next%reflection=edit%reflection
        if(literal(11))next%transmission=edit%transmission
        if(literal(12))next%ior=edit%ior
        if(literal(13))next%absorption_distance=edit%absorption_distance
        where(literal(14:))next%tint=edit%tint
    end subroutine

    subroutine apply_detail(item,edit,error)
        type(material_definition),intent(inout) :: item
        type(material_detail_edit),intent(in) :: edit
        character(:),allocatable,intent(out) :: error
        type(surface_detail) :: next
        logical :: literal(detail_count)

        error='Choose a map, a strength or an optical property.'
        if(.not.has_detail_edit(edit))return
        literal=detail_literals(edit)
        error='Choose a valid map channel, strength from 0 to 100 and optical response from 0 to 100%.'
        if(edit%albedo< -1.or.edit%albedo>1)return
        next=item%detail
        if(edit%albedo/=-1)next%albedo=edit%albedo==1
        where(edit%channel/=-1)next%channel=edit%channel
        call update_detail(next,edit,literal)
        if(edit%boundary/=-1)next%boundary=edit%boundary
        if(edit%ray_depth/=-1)next%ray_depth=edit%ray_depth
        if(next%boundary<0.or.next%boundary>1)error='Choose a thin sheet or a closed volume.'
        if(next%ray_depth<1.or.next%ray_depth>max_ray_depth)error='Choose a ray depth from 1 to '//integer_text(max_ray_depth)//'.'
        if(.not.valid_channel(15,next%ior))error='Use a refractive index from 1 to 4.'
        if(.not.valid_channel(distance_channel,next%absorption_distance))error='Use an absorption distance from 0 to 1e12.'
        if(.not.next%valid())return
        error='Assign a project image or field before configuring material maps.'
        if(item%texture==0.and.(any(next%channel/=0).or..not.next%albedo))return
        item%detail=next
        where(literal)item%bindings(4:first_mapping-1)=0
        error=''
    end subroutine

    pure logical function closed_transmission(item) result(closed)
        type(material_definition),intent(in) :: item
        closed=item%detail%boundary==1.and.item%detail%transmission>0
    end function

    ! A closed medium must cover one complete volume. Redundant assignments
    ! of the body material on individual faces do not change the boundary.
    pure logical function valid_boundary(library,kind,fields) result(valid)
        type(material_library),intent(in) :: library
        integer,intent(in) :: kind,fields(:)
        integer :: i,id

        valid=.true.
        if(kind==3.and.all(fields(9:)==0.or.fields(9:)==fields(8)))return
        do i=8,size(fields)
            id=fields(i)
            if(id==0)cycle
            if(closed_transmission(library%items(id)))then
                valid=.false.
                return
            end if
        end do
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
                if(.not.same_detail(x%detail,y%detail))return
                if(x%encoded_field.neqv.y%encoded_field)return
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
            item%detail%absorption_distance=item%detail%absorption_distance*scale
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

    pure function material_quantity(channel,projection) result(quantity)
        integer,intent(in) :: channel,projection
        character(6) :: quantity
        logical :: lengths(2)

        select case(channel)
        case(distance_channel)
            quantity='Length'
        case(first_mapping:first_mapping+1)
            lengths=projection_lengths(projection)
            quantity=merge('Length','Number',lengths(channel-first_mapping+1))
        case(first_mapping+4)
            quantity='Angle'
        case default
            quantity='Number'
        end select
    end function

    logical function material_parameter(design,handle,channel,projection) result(ok)
        type(studio_design_t),intent(in) :: design
        integer,intent(in) :: handle
        integer,optional,intent(in) :: channel,projection
        integer :: mode
        character(6) :: quantity

        mode=projection_uv
        if(present(projection))mode=projection
        quantity='Number'
        if(present(channel))quantity=material_quantity(channel,mode)
        ok=.false.
        if(handle<1.or.handle>design%model%definition_count())return
        associate(link=>design%links(handle))
            ok=link%kind==0.and.link%independent.and.(link%angle.eqv.(quantity=='Angle')).and.(link%number.eqv.(quantity=='Number'))
        end associate
    end function

    pure logical function material_is_driven(item)
        type(material_definition),intent(in) :: item
        material_is_driven=any(item%bindings/=0).or.allocated(item%inputs)
    end function

    subroutine clear_field(item)
        type(material_definition),intent(inout) :: item
        item%field=''
        item%encoded_field=.false.
        if(allocated(item%inputs))deallocate(item%inputs)
    end subroutine

    ! A field has square tiles. The stored image height already carries the
    ! per-face resolution across history, project reloads and domain changes.
    pure integer function field_resolution(item,textures) result(resolution)
        type(material_definition),intent(in) :: item
        type(texture_store),intent(in) :: textures
        integer :: dims(2)

        resolution=256
        if(item%field=='')return
        dims=texture_dimensions(textures,item%texture)
        if(dims(2)>0)resolution=dims(2)
    end function

    ! A UVW field stores the six face tiles in one immutable image. The
    ! existing texture store therefore accounts for all faces as one edit.
    subroutine bake_field(item,text,inputs,textures,error,used,pixels)
        type(material_definition),intent(inout) :: item
        character(*),intent(in) :: text
        type(field_input),intent(in) :: inputs(:)
        type(texture_store),intent(inout) :: textures
        character(:),allocatable,intent(out) :: error
        integer,optional,allocatable,intent(out) :: used(:)
        type(raster_texture) :: tile
        integer,optional,intent(in) :: pixels
        integer :: resolution,width,status
        logical :: volume

        resolution=field_resolution(item,textures)
        if(present(pixels))resolution=pixels
        error='Choose a field resolution between 1 and 1024 pixels per side.'
        if(resolution<1.or.resolution>1024)return
        volume=item%mapping%projection==projection_uvw
        width=merge(6,1,volume)*resolution
        if(volume)then
            error='Volume UVW requires a power of two from 2 to 1024 pixels per face.'
            if(.not.valid_uvw_extent([width,resolution]))return
        end if
        allocate(tile%pixels(width,resolution),stat=status)
        if(status/=0)then
            error='Could not allocate the field. Reduce its resolution or free memory.'
            return
        end if
        call sample_field(text,tile%pixels,error,inputs=inputs,used=used,volume=volume)
        if(len(error)==0)call intern_texture(textures,tile,item%texture,error)
    end subroutine bake_field

    ! Changing domains must not silently turn a project Number named W
    ! into a coordinate or bind an existing W coordinate to a project Number.
    subroutine remap_field(item,textures,error,pixels)
        integer,optional,intent(in) :: pixels
        type(material_definition),intent(inout) :: item
        type(texture_store),intent(inout) :: textures
        character(:),allocatable,intent(out) :: error
        type(field_input),allocatable :: inputs(:)
        character(256) :: text

        text=item%field
        call field_arguments(item,inputs)
        call bake_field(item,text,inputs,textures,error,pixels=pixels)
    end subroutine remap_field

    ! Compile against the available dimensionless Numbers only on a formula edit.
    ! For subsequent updates the persistent IDs avoid scanning all project objects.
    subroutine generate_field(item,text,design,textures,error,pixels)
        integer,optional,intent(in) :: pixels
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
        call bake_field(item,text,inputs(:n),textures,error,used,pixels)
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
        item%encoded_field=len(error)>0
        if(.not.item%encoded_field)item%field=text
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

    subroutine resolve_definition(item,design,error,model_unit)
        type(material_definition),intent(inout) :: item
        class(studio_design_t),optional,intent(in) :: design
        character(:),allocatable,intent(out) :: error
        integer,optional,intent(in) :: model_unit
        type(material_detail_edit) :: edit
        real(rk) :: value
        real(dp) :: amount
        integer :: i,handle,powers(2)
        character(6) :: quantity
        logical :: found

        error=''
        do i=1,size(item%bindings)
            if(item%bindings(i)==0)cycle
            if(i>=first_mapping)then
                error='Choose a tiled texture before linking its mapping.'
                if(item%texture<=0.or.item%mapping%projection==projection_uvw)return
            end if
            quantity=material_quantity(i,item%mapping%projection)
            error='Material “'//trim(item%name)//'” needs a project '//trim(quantity)//' parameter for '//trim(linked_channels(i))//'.'
            if(.not.present(design))return
            handle=design%local_handle(item%bindings(i))
            if(.not.material_parameter(design,handle,i,item%mapping%projection))return
            call design%model%read_parameter(handle,value,found,powers)
            if(.not.found)return
            amount=real(value,dp)
            if(quantity=='Angle')then
                if(any(powers/=[0,1]))return
                amount=amount*(180.0_dp/acos(-1.0_dp))
            else if(quantity=='Length')then
                if(any(powers/=0).and.any(powers/=[1,0]))return
                amount=display_length(amount,design%unit,model_unit)
            else if(any(powers/=0))then
                return
            end if
            if(i>=first_mapping)then
                select case(i-first_mapping)
                case(0:1)
                    item%mapping%scale(i-first_mapping+1)=amount
                case(2:3)
                    item%mapping%offset(i-first_mapping-1)=amount
                case default
                    item%mapping%rotation=amount
                end select
                error='Use positive tile sizes and finite offsets and rotation.'
                if(.not.item%mapping%valid())return
                error=''
                cycle
            end if
            if(.not.valid_channel(i,amount))then
                error='Material “'//trim(item%name)//'” requires '//trim(material_channels(i))//' between '
                select case(i)
                case(15)
                    error=error//'1 and 4.'
                case(distance_channel)
                    error=error//'0 and 1e12 model units.'
                case(7:12)
                    error=error//'0 and 100.'
                case default
                    error=error//'0 and 100%.'
                end select
                return
            end if
            select case(i)
            case(1)
                item%value%opacity=nint(value*255/100)
            case(2)
                item%value%metallic=nint(value)
            case(3)
                item%value%roughness=nint(value)
            case default
                call set_detail_value(edit,i-3,amount)
            end select
            error=''
        end do
        call update_detail(item%detail,edit,detail_literals(edit))
    end subroutine

    subroutine resolve_materials(library,design,error,textures,changed,validate,model_unit)
        integer,optional,intent(in) :: model_unit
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
            call resolve_definition(library%items(i),design,error,model_unit)
            if(len(error)>0)return
        end do
    end subroutine

    pure logical function valid_definition(item) result(ok)
        type(material_definition),intent(in) :: item
        ok=.false.
        if(allocated(item%inputs).and.item%field=='')return
        if(item%encoded_field.and.(item%field/=''.or.item%texture==0))return
        if(.not.item%detail%valid())return
        if(item%name=='')then
            ok=all(item%bindings==0).and.item%texture==0.and.item%field==''.and..not.uses_detail(item)
            return
        end if
        if(item%texture<0)return
        if(any(item%bindings(first_mapping:)>0).and.(item%texture==0.or.item%mapping%projection==projection_uvw))return
        if(item%texture==0.and.(item%field/=''.or.any(item%detail%channel/=0).or..not.item%detail%albedo))return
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
            if(library%items(i)%encoded_field.and.version<detail_version)then
                status=1
                return
            end if
            write(unit,iostat=status)id
            if(status/=0)return
            ! Format 17 extends the map record even for untextured finishes.
            ! A negative marker omits the entire default detail payload.
            if(uses_detail(library%items(i)))then
                status=1
                if(version<detail_version)return
                if(version<optics_version.and.uses_optics(library%items(i)))return
                associate(d=>library%items(i)%detail)
                    write(unit,iostat=status)merge(1,0,d%albedo),d%channel,d%strength,d%specular,d%anisotropy, &
                        d%clearcoat,library%items(i)%bindings(4:12)
                    if(status==0.and.version>=optics_version)write(unit,iostat=status)d%reflection,d%transmission, &
                        d%ior,d%absorption_distance,d%tint,d%boundary,d%ray_depth,library%items(i)%bindings(13:first_mapping-1)
                end associate
            else if(version>=detail_version)then
                write(unit,iostat=status)-1
            end if
            if(status/=0)return
            if(id==0)cycle
            if(version>=mapping_version)then
                write(unit,iostat=status)library%items(i)%bindings(first_mapping:)
                if(status/=0)return
            else if(any(library%items(i)%bindings(first_mapping:)>0))then
                status=1
                return
            end if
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
            ! -1 denotes a field tile frozen without its source expression.
            if(library%items(i)%encoded_field)then
                write(unit,iostat=status)-1
                if(status/=0)return
                cycle
            end if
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
        integer :: i,id,wrap,n,j,attachment,albedo
        status=0
        do i=1,material_slots(library)
            read(unit,iostat=status)id
            if(status/=0)return
            status=1
            if(id<0.or.(id>0.and.library%items(i)%name==''))return
            library%items(i)%texture=id
            status=0
            if(version>=detail_version)then
                read(unit,iostat=status)albedo
                if(status/=0)return
                if(albedo/=-1)then
                    status=1
                    if(albedo<0.or.albedo>1.or.library%items(i)%name=='')return
                    associate(d=>library%items(i)%detail)
                        d%albedo=albedo==1
                        read(unit,iostat=status)d%channel,d%strength,d%specular,d%anisotropy,d%clearcoat, &
                            library%items(i)%bindings(4:12)
                        if(status==0.and.version>=optics_version)read(unit,iostat=status)d%reflection,d%transmission, &
                            d%ior,d%absorption_distance,d%tint,d%boundary,d%ray_depth,library%items(i)%bindings(13:first_mapping-1)
                    end associate
                    if(status/=0)return
                    status=1
                    if(.not.valid_definition(library%items(i)))return
                    status=0
                end if
            end if
            if(id==0)cycle
            if(version>=mapping_version)then
                read(unit,iostat=status)library%items(i)%bindings(first_mapping:)
                if(status/=0)return
                status=1
                if(any(library%items(i)%bindings(first_mapping:)<0))return
            end if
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
                if(m%projection==projection_uvw.and.any(library%items(i)%bindings(first_mapping:)>0))return
            end associate
            status=0
            if(version<8)cycle
            read(unit,iostat=status)n
            if(status/=0)return
            if(n==0)cycle
            if(n==-1.and.version>=detail_version)then
                library%items(i)%encoded_field=.true.
                cycle
            end if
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
                    item%value%roughness,item%bindings(:3)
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
            read(unit,iostat=status)item%name,item%value%rgb,item%value%opacity,item%value%metallic, &
                item%value%roughness,item%bindings(:3)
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
