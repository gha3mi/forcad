! User-defined project lights. Evaluate expressions on edits and keep the
! rendering input independent of the design graph and editor state.
module studio_lights
    use, intrinsic :: iso_fortran_env, only: real64,real32,int64,file_storage_size
    use forcad, only: coordinate_frame,rk
    use forcad_environment, only: environment_settings,same_environment
    use forcad_rgbe, only: valid_radiance,max_rgbe_pixels,max_rgbe_axis,radiance_pixel_bytes
    use studio_system_memory, only: operation_memory_budget
    use forcad_lights, only: light_source,same_source
    use forcad_parameters, only: name_index,expression,quantity,compile_expression,evaluate_expression, &
        remap_expression,length_scale
    use studio_dimensions, only: studio_design_t,dimension_edit,rename_parameter
    use studio_coordinate_frames, only: frame_collection
    use studio_materials, only: valid_material_name
    use studio_units, only: model_units,display_length,unit_m
    use studio_project_stream, only: remaining_file_units,integer_units,real_units
    use studio_presentation_text, only: integer_text
    implicit none(type,external)
    private

    character(*),parameter,public :: light_fields(*)=[character(11)::'x','y','z','dx','dy','dz','up_x','up_y','up_z', &
        'r','g','b','temperature','intensity','inner','outer','width','height','cutoff','tolerance']
    character(*),parameter,public :: shadow_masks(*)=[character(16)::'none','surfaces','volumes','surfaces+volumes', &
        'meshes','surfaces+meshes','volumes+meshes','all']
    integer,parameter :: base_fields=19 ! Project format 14
    type,public :: light_definition
        character(64) :: name=''
        integer :: frame=0  ! -1 camera, 0 World, positive named frame index
        type(light_source) :: value=light_source()
        character(256) :: expression(size(light_fields))=''
    end type

    character(*),parameter,public :: environment_fields(*)=[character(13)::'horizon_r','horizon_g','horizon_b', &
        'zenith_r','zenith_g','zenith_b','ground_r','ground_g','ground_b','dx','dy','dz','diameter','sun_intensity', &
        'intensity','rotation']
    type,public :: environment_definition
        type(environment_settings) :: value=environment_settings()
        integer :: image=0 ! 0 selects procedural sky without discarding the project panorama
        character(256) :: expression(size(environment_fields))=''
    end type

    ! The panorama lives outside the editable definitions. Adjusting a light
    ! or rotating the sky never copies pixels into a staging or Undo record.
    type,public :: environment_image
        integer :: id=0,last_id=0
        integer(int64) :: revision=0
        real(real32),allocatable :: pixels(:,:,:)
    end type

    type,public :: light_set
        type(environment_definition) :: environment
        integer :: asset=0
        type(light_definition),allocatable :: items(:)
    end type

    public :: uses_environment,environment_values,set_environment_values,move_lights,move_panorama
    public :: read_environment,write_environment,stamp_panorama
    public :: uses_shadows,light_slots,light_count,light_id,light_values,set_light_values,world_light
    public :: same_lights,driven_lights,resolve_lights,import_lights,read_lights,write_lights

contains

    pure function environment_values(item) result(values)
        type(environment_definition),intent(in) :: item
        real(real64) :: values(size(environment_fields))
        associate(v=>item%value)
            values=[v%horizon,v%zenith,v%ground,v%direction,v%diameter,v%sun_intensity,v%intensity,v%rotation]
        end associate
    end function

    pure subroutine set_environment_values(item,values)
        type(environment_definition),intent(inout) :: item
        real(real64),intent(in) :: values(size(environment_fields))
        associate(v=>item%value)
            v%horizon=values(1:3)
            v%zenith=values(4:6)
            v%ground=values(7:9)
            v%direction=values(10:12)
            v%diameter=values(13)
            v%sun_intensity=values(14)
            v%intensity=values(15)
            v%rotation=values(16)
        end associate
    end subroutine

    pure logical function uses_environment(lights) result(used)
        type(light_set),intent(in) :: lights
        associate(sky=>lights%environment)
            used=lights%asset/=0.or.sky%image/=0.or..not.same_environment(sky%value,environment_settings()).or. &
                any(sky%expression/='')
        end associate
    end function

    subroutine move_lights(source,destination)
        type(light_set),intent(inout) :: source
        type(light_set),intent(out) :: destination
        call move_alloc(source%items,destination%items)
        destination%environment=source%environment
        destination%asset=source%asset
    end subroutine

    subroutine move_panorama(source,destination)
        type(environment_image),intent(inout) :: source
        type(environment_image),intent(inout) :: destination
        call move_alloc(source%pixels,destination%pixels)
        ! Do not recycle an ID when an import is undone or an image removed.
        destination%last_id=max(destination%last_id,source%last_id)
        destination%id=source%id
        destination%revision=source%revision
        source%id=0
        source%revision=0
    end subroutine

    ! Project IDs persist. Cache revisions are process-local so two open
    ! documents may both have image 1 without sharing stale filters.
    subroutine stamp_panorama(image,id)
        type(environment_image),intent(inout) :: image
        integer,intent(in) :: id
        integer(int64),save :: counter=0
        integer(int64) :: revision

        !$omp atomic capture
        counter=counter+1
        revision=counter
        !$omp end atomic
        image%revision=revision
        image%id=id
        image%last_id=id
    end subroutine

    pure integer function light_slots(lights) result(n)
        type(light_set),intent(in) :: lights
        n=0
        if(allocated(lights%items))n=size(lights%items)
    end function

    pure integer function light_count(lights) result(n)
        type(light_set),intent(in) :: lights
        n=0
        if(allocated(lights%items))n=count(lights%items%name/='')
    end function

    pure logical function uses_shadows(lights) result(extended)
        type(light_set),intent(in) :: lights
        type(light_source),parameter :: base=light_source()
        integer :: i

        extended=.true.
        do i=1,light_slots(lights)
            associate(item=>lights%items(i),v=>lights%items(i)%value)
                if(item%name=='')cycle
                if(v%shadows.or.v%samples/=base%samples.or.v%casters/=base%casters.or.v%receivers/=base%receivers)return
                if(v%tolerance>0.or.item%expression(base_fields+1)/='')return
            end associate
        end do
        extended=.false.
    end function

    pure integer function light_id(lights,name) result(id)
        type(light_set),intent(in) :: lights
        character(*),intent(in) :: name
        integer :: i
        id=0
        if(name=='')return
        do i=1,light_slots(lights)
            if(lights%items(i)%name/=name)cycle
            id=i
            return
        end do
    end function

    pure function light_values(item) result(values)
        type(light_definition),intent(in) :: item
        real(real64) :: values(size(light_fields))
        associate(v=>item%value)
            values=[v%position,v%direction,v%up,v%color,v%temperature,v%intensity,v%inner,v%outer,v%width,v%height, &
                v%cutoff,v%tolerance]
        end associate
    end function

    pure subroutine set_light_values(item,values)
        type(light_definition),intent(inout) :: item
        real(real64),intent(in) :: values(size(light_fields))
        associate(v=>item%value)
            v%position=values(1:3)
            v%direction=values(4:6)
            v%up=values(7:9)
            v%color=values(10:12)
            v%temperature=values(13)
            v%intensity=values(14)
            v%inner=values(15)
            v%outer=values(16)
            v%width=values(17)
            v%height=values(18)
            v%cutoff=values(19)
            v%tolerance=values(20)
        end associate
    end subroutine

    pure function world_light(item,frames) result(source)
        type(light_definition),intent(in) :: item
        type(frame_collection),intent(in) :: frames
        type(light_source) :: source
        type(coordinate_frame) :: placement

        source=item%value
        source%camera=item%frame==-1
        if(item%frame<=0)return
        placement=frames%placement_at(item%frame)
        source%position=placement%point_to_world(source%position)
        source%direction=placement%vector_to_world(source%direction)
        source%up=placement%vector_to_world(source%up)
    end function

    pure logical function same_lights(a,b) result(same)
        type(light_set),intent(in) :: a,b
        integer :: i
        same=.false.
        if(light_count(a)/=light_count(b).or.a%asset/=b%asset)return
        associate(x=>a%environment,y=>b%environment)
            if(x%image/=y%image.or..not.same_environment(x%value,y%value))return
            if(any(x%expression/=y%expression))return
        end associate
        do i=1,min(light_slots(a),light_slots(b))
            associate(x=>a%items(i),y=>b%items(i))
                if(x%name/=y%name)return
                if(x%name=='')cycle
                if(x%frame/=y%frame.or..not.same_source(x%value,y%value))return
                if(any(x%expression/=y%expression))return
            end associate
        end do
        same=.true.
    end function

    pure logical function driven_lights(lights) result(driven)
        type(light_set),intent(in) :: lights
        integer :: i
        driven=.true.
        if(any(lights%environment%expression/=''))return
        do i=1,light_slots(lights)
            if(any(lights%items(i)%expression/=''))return
        end do
        driven=.false.
    end function

    ! Build a shared symbol table once for a batch. Keep original identifiers
    ! available during a rename so Core rewrites only the bound tokens.
    subroutine light_symbols(design,unit,edit,names,values,ids,renamed)
        class(studio_design_t),optional,intent(in) :: design
        integer,intent(in) :: unit
        type(dimension_edit),optional,intent(in) :: edit
        type(name_index),intent(out) :: names
        type(quantity),allocatable,intent(out) :: values(:)
        integer,allocatable,intent(out) :: ids(:)
        integer,intent(out) :: renamed
        integer :: i,n,slot,rename
        character(:),allocatable :: key
        logical :: found
        type(quantity) :: q

        n=0
        renamed=0
        rename=0
        if(present(edit))then
            if(edit%management==rename_parameter)rename=edit%source
        end if
        if(present(design))n=design%model%definition_count()
        allocate(values(n),ids(n))
        ids=0
        do i=1,n
            call design%model%read_parameter(i,q%value,found,q%powers)
            if(.not.found)cycle
            key=design%model%name(i)
            if(rename==i)key=edit%parameter
            call names%insert(key,slot)
            if(rename==i)renamed=slot
            if(all(q%powers==[1,0]))q%value=display_length(q%value,design%unit,unit)
            ids(slot)=i
            values(slot)=q
        end do
    end subroutine

    ! Preserve references to feature dimensions when a branch is pruned at save.
    ! Roots are local handles, just like live patch outputs.
    subroutine resolve_lights(lights,design,unit,frames,error,edit,roots)
        type(light_set),intent(inout) :: lights
        class(studio_design_t),optional,intent(in) :: design
        integer,intent(in) :: unit
        type(frame_collection),optional,intent(in) :: frames
        character(:),allocatable,intent(out) :: error
        type(dimension_edit),optional,intent(in) :: edit
        integer,allocatable,optional,intent(out) :: roots(:)
        type(name_index) :: names
        type(quantity),allocatable :: values(:)
        type(quantity) :: result
        type(expression) :: formula
        integer,allocatable :: ids(:),refs(:)
        logical,allocatable :: used(:)
        integer :: i,renamed,frame_count
        real(real64) :: fields(size(light_fields)),sky_fields(size(environment_fields))
        real(rk) :: scale
        character(:),allocatable :: prefix

        error=''
        if(present(roots))allocate(roots(0))
        if(light_slots(lights)==0.and..not.uses_environment(lights))return
        frame_count=0
        if(present(frames))frame_count=frames%count()
        scale=length_scale(trim(model_units(unit)))
        if(driven_lights(lights))then
            call light_symbols(design,unit,edit,names,values,ids,renamed)
            if(present(roots))allocate(used(size(ids)),source=.false.)
        end if
        do i=1,light_slots(lights)
            associate(item=>lights%items(i))
                if(item%name=='')cycle
                error='Choose a unique light name without leading spaces or control characters.'
                if(.not.valid_material_name(item%name))return
                if(any(lights%items(:i-1)%name==item%name))return
                prefix='Light “'//trim(item%name)//'” '
                error=prefix//'references an unknown coordinate frame.'
                if(item%frame< -1.or.item%frame>frame_count)return
                item%value%camera=item%frame==-1
                fields=light_values(item)
                call resolve_fields(item%expression,light_fields,fields,[15,16],[1,2,3,17,18,19,20])
                if(len(error)>0)return
                call set_light_values(item,fields)
                error=trim(item%value%issue(display_length(1.0_real64,unit,unit_m)))
                if(len(error)>0)then
                    error=prefix//error
                    return
                end if
            end associate
        end do
        associate(sky=>lights%environment)
            error='Choose an imported project panorama or the procedural sky.'
            if(lights%asset<0.or.(sky%image/=0.and.sky%image/=lights%asset))return
            if(any(sky%expression/=''))then
                prefix='Environment '
                sky_fields=environment_values(sky)
                call resolve_fields(sky%expression,environment_fields,sky_fields,[13,16],[integer::])
                if(len(error)>0)return
                call set_environment_values(sky,sky_fields)
            end if
            error=trim(sky%value%issue())
            if(len(error)>0)return
        end associate
        if(allocated(used))roots=pack(ids,used)

    contains

        subroutine resolve_fields(expressions,labels,numbers,angles,lengths)
            character(256),intent(inout) :: expressions(:)
            character(*),intent(in) :: labels(:)
            real(real64),intent(inout) :: numbers(:)
            integer,intent(in) :: angles(:),lengths(:)
            integer :: j,k

            do j=1,size(numbers)
                if(expressions(j)=='')cycle
                call compile_expression(expressions(j),names,scale,formula,refs,error)
                if(len(error)>0)then
                    error=prefix//trim(labels(j))//' — '//error
                    return
                end if
                if(present(roots))then
                    do k=1,size(refs)
                        used(refs(k))=.true.
                    end do
                end if
                if(renamed>0)then
                    call names%rename(renamed,edit%after)
                    call remap_expression(formula,names,0,renamed)
                    call names%rename(renamed,edit%parameter)
                    error=prefix//'expression exceeds 256 characters after renaming.'
                    if(len(formula%text)>len(expressions(j)))return
                    expressions(j)=formula%text
                end if
                call evaluate_expression(formula,values,result,error)
                if(len(error)>0)then
                    error=prefix//trim(labels(j))//' — '//error
                    return
                end if
                numbers(j)=result%value
                if(all(result%powers==0))cycle
                if(any(angles==j))then
                    error=prefix//trim(labels(j))//' needs an angle.'
                    if(any(result%powers/=[0,1]))return
                    numbers(j)=result%value*(180.0_rk/acos(-1.0_rk))
                else if(any(lengths==j))then
                    error=prefix//trim(labels(j))//' needs a length.'
                    if(any(result%powers/=[1,0]))return
                else
                    error=prefix//trim(labels(j))//' needs a number.'
                    return
                end if
            end do
            error=''
        end subroutine
    end subroutine

    ! Project import takes the evaluated result like material transfer. Named
    ! frames become fixed world coordinates, never a namesake in another file.
    subroutine import_lights(lights,source,frames,scale,unit,error)
        type(light_set),intent(inout) :: lights
        type(light_set),intent(in) :: source
        type(frame_collection),intent(in) :: frames
        real(real64),intent(in) :: scale
        integer,intent(in) :: unit
        character(:),allocatable,intent(out) :: error
        type(light_definition) :: item
        character(:),allocatable :: suffix
        integer :: i,n,k
        type(light_set) :: pending

        error=''
        k=light_slots(lights)
        allocate(pending%items(k+light_count(source)))
        if(k>0)pending%items(:k)=lights%items
        do i=1,light_slots(source)
            if(source%items(i)%name=='')cycle
            item=source%items(i)
            error='An imported light references a missing working frame.'
            if(item%frame>frames%count().or.item%frame< -1)return
            item%value=world_light(item,frames)
            item%frame=min(0,item%frame)
            item%expression=''
            associate(v=>item%value)
                v%position=v%position*scale
                v%width=v%width*scale
                v%height=v%height*scale
                v%cutoff=v%cutoff*scale
                v%tolerance=v%tolerance*scale
                error=trim(v%issue(display_length(1.0_real64,unit,unit_m)))
                if(len(error)>0)return
            end associate
            n=1
            do while(any(pending%items(:k)%name==item%name))
                n=n+1
                suffix=' ('//integer_text(n)//')'
                item%name=trim(source%items(i)%name(:len(item%name)-len(suffix)))//suffix
            end do
            k=k+1
            pending%items(k)=item
        end do
        call move_alloc(pending%items,lights%items)
    end subroutine

    ! Project files always include the asset. History includes its samples
    ! only when an image is imported, replaced or removed.
    subroutine write_environment(unit,lights,status,image)
        integer,intent(in) :: unit
        type(light_set),intent(in) :: lights
        integer,intent(out) :: status
        type(environment_image),intent(in),optional :: image
        integer :: i,n

        associate(sky=>lights%environment,v=>lights%environment%value)
            write(unit,iostat=status)lights%asset,sky%image,merge(1,0,[v%enabled,v%background,v%diffuse,v%specular, &
                v%sun,v%external_sun]),environment_values(sky)
            if(status/=0)return
            do i=1,size(sky%expression)
                n=len_trim(sky%expression(i))
                write(unit,iostat=status)n,sky%expression(i)(:n)
                if(status/=0)return
            end do
        end associate
        if(.not.present(image))return
        status=1
        if(image%id/=lights%asset)return
        if(image%id/=0)then
            if(.not.allocated(image%pixels))return
            if(.not.valid_radiance(image%pixels))return
            write(unit,iostat=status)size(image%pixels,2),size(image%pixels,3),image%pixels
            if(status/=0)return
        else
            status=0
        end if
    end subroutine

    subroutine read_environment(unit,lights,status,image)
        integer,intent(in) :: unit
        type(light_set),intent(inout) :: lights
        integer,intent(out) :: status
        type(environment_image),intent(out),optional :: image
        real(real64) :: fields(size(environment_fields))
        integer :: flags(6),i,n,width,height
        integer(int64) :: count

        associate(sky=>lights%environment,v=>lights%environment%value)
            read(unit,iostat=status)lights%asset,sky%image,flags,fields
            if(status/=0)return
            status=1
            if(lights%asset<0.or.(sky%image/=0.and.sky%image/=lights%asset))return
            if(any(flags<0).or.any(flags>1))return
            v%enabled=flags(1)==1
            v%background=flags(2)==1
            v%diffuse=flags(3)==1
            v%specular=flags(4)==1
            v%sun=flags(5)==1
            v%external_sun=flags(6)==1
            call set_environment_values(sky,fields)
            if(.not.v%valid())return
            sky%expression=''
            do i=1,size(sky%expression)
                read(unit,iostat=status)n
                if(status/=0)return
                if(n==0)cycle
                status=1
                if(n<0.or.n>len(sky%expression(i)))return
                read(unit,iostat=status)sky%expression(i)(:n)
                if(status/=0)return
            end do
        end associate
        if(.not.present(image).or.lights%asset==0)return
        read(unit,iostat=status)width,height
        if(status/=0)return
        status=1
        if(min(width,height)<1.or.max(width,height)>max_rgbe_axis)return
        count=int(width,int64)*height
        if(count>max_rgbe_pixels.or.count*3*(storage_size(0.0_real32)/file_storage_size)>remaining_file_units(unit))return
        if(count*radiance_pixel_bytes>operation_memory_budget())return
        allocate(image%pixels(3,width,height),stat=status)
        if(status/=0)return
        read(unit,iostat=status)image%pixels
        if(status/=0)return
        status=1
        if(.not.valid_radiance(image%pixels))return
        call stamp_panorama(image,lights%asset)
        status=0
    end subroutine

    subroutine write_lights(unit,lights,status,with_shadows)
        integer,intent(in) :: unit
        type(light_set),intent(in) :: lights
        integer,intent(out) :: status
        logical,intent(in) :: with_shadows
        integer :: i,j,n,nf
        real(real64) :: fields(size(light_fields))

        nf=merge(size(fields),base_fields,with_shadows)
        write(unit,iostat=status)light_slots(lights)
        do i=1,light_slots(lights)
            if(status/=0)return
            associate(item=>lights%items(i))
                fields=light_values(item)
                write(unit,iostat=status)item%name,item%frame,item%value%kind,merge(1,0,item%value%visible),fields(:nf)
                if(status/=0)return
                if(with_shadows)then
                    write(unit,iostat=status)merge(1,0,item%value%shadows),item%value%samples, &
                        item%value%casters,item%value%receivers
                    if(status/=0)return
                end if
                do j=1,nf
                    n=len_trim(item%expression(j))
                    write(unit,iostat=status)n,item%expression(j)(:n)
                    if(status/=0)return
                end do
            end associate
        end do
    end subroutine

    subroutine read_lights(unit,lights,status,with_shadows)
        integer,intent(in) :: unit
        type(light_set),intent(out) :: lights
        integer,intent(out) :: status
        real(real64) :: fields(size(light_fields))
        logical,intent(in) :: with_shadows
        integer :: i,j,n,m,visible,nf,minimum,shadows

        fields=0.0_real64
        nf=merge(size(fields),base_fields,with_shadows)
        minimum=64+(3+nf+merge(4,0,with_shadows))*integer_units+nf*real_units
        read(unit,iostat=status)n
        if(status/=0)return
        status=1
        if(n<0.or.n>remaining_file_units(unit)/minimum)return
        allocate(lights%items(n),stat=status)
        if(status/=0)return
        do i=1,n
            associate(item=>lights%items(i))
                read(unit,iostat=status)item%name,item%frame,item%value%kind,visible,fields(:nf)
                if(status/=0)return
                if(with_shadows)then
                    read(unit,iostat=status)shadows,item%value%samples,item%value%casters,item%value%receivers
                    if(status/=0)return
                    status=1
                    if(shadows<0.or.shadows>1)return
                    item%value%shadows=shadows==1
                end if
                status=1
                if(visible<0.or.visible>1.or.item%frame< -1)return
                item%value%visible=visible==1
                item%value%camera=item%frame==-1
                call set_light_values(item,fields)
                if(.not.item%value%valid())return
                do j=1,nf
                    read(unit,iostat=status)m
                    if(status/=0)return
                    if(m==0)cycle
                    status=1
                    if(m<1.or.m>len(item%expression(j)))return
                    read(unit,iostat=status)item%expression(j)(:m)
                    if(status/=0)return
                end do
                if(item%name=='')item=light_definition()
            end associate
        end do
    end subroutine

end module studio_lights
