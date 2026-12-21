module studio_textures
    use, intrinsic :: iso_c_binding, only: c_int,c_int32_t,c_char,c_ptr,c_f_pointer
    use, intrinsic :: iso_fortran_env, only: int64
    use forcad_raster, only: raster_texture,move_texture
    use studio_project_stream, only: remaining_file_units
    implicit none(type,external)
    private
    public :: texture_store,texture_count,texture_exists,load_texture,intern_texture,copy_texture,truncate_textures
    public :: filter_data_maps,texture_storage,uses_pending_texture,stage_texture_match,verify_texture_match
    public :: stage_import_backup,backup_pending,compress_import
    public :: write_textures,read_textures,move_textures,texture_dimensions,prepare_textures,release_textures

    integer,parameter :: max_file=64*1024**2,max_axis=8192,max_pixels=4096**2,max_assets=1024
    integer,parameter :: store_bytes=256*1024**2
    character(*),parameter :: full_message='Texture storage is full. Use a smaller image.'

    ! Preserve the full decoded reservation even when only the sanitized PNG is resident.
    type :: texture_record
        integer :: dims(2)=0,bytes=0
        integer(int64) :: fingerprint=0
        logical :: pending=.false.
        character(kind=c_char),allocatable :: png(:)
    end type

    ! Only a worker import owns an in-flight backup. Dropping a cancelled
    ! job frees both arrays without publishing either one to the project.
    type,extends(raster_texture),public :: texture_import
        private
        type(texture_record) :: backup
        integer(c_int32_t),allocatable :: snapshot(:,:)
        integer :: destination=0
    end type

    ! IDs are stable slots. Undo records refer to them without copying any image data.
    type :: texture_store
        type(raster_texture),allocatable :: items(:)
        type(texture_record),allocatable,private :: cache(:)
    end type texture_store

    interface
        integer(c_int) function studio_texture_decode(source,length,file,bytes,axis,pixels,handle,data,w,h) bind(c)
            import :: c_int,c_char,c_ptr
            implicit none
            integer(c_int),value :: length,file,bytes,axis,pixels
            character(kind=c_char),intent(in) :: source(length)
            type(c_ptr),intent(out) :: handle,data
            integer(c_int),intent(out) :: w,h
        end function studio_texture_decode
        integer(c_int) function studio_texture_encode(image,w,h,handle,data,length) bind(c)
            import :: c_int,c_int32_t,c_ptr
            implicit none
            integer(c_int),value :: w,h
            integer(c_int32_t),intent(in) :: image(w,h)
            type(c_ptr),intent(out) :: handle,data
            integer(c_int),intent(out) :: length
        end function studio_texture_encode
        subroutine studio_texture_free(handle) bind(c)
            import :: c_ptr
            implicit none
            type(c_ptr),value :: handle
        end subroutine studio_texture_free
    end interface

contains

    pure integer function texture_count(store) result(n)
        type(texture_store),intent(in) :: store

        n=0
        if(allocated(store%items))n=size(store%items)
    end function texture_count

    pure logical function texture_exists(store,id) result(found)
        type(texture_store),intent(in) :: store
        integer,intent(in) :: id

        found=id>=1.and.id<=texture_count(store)
        if(found)found=allocated(store%items(id)%pixels).or.allocated(store%cache(id)%png)
    end function texture_exists

    pure function texture_dimensions(store,id) result(dims)
        type(texture_store),intent(in) :: store
        integer,intent(in) :: id
        integer :: dims(2)

        dims=0
        if(texture_exists(store,id))dims=store%cache(id)%dims
    end function texture_dimensions

    subroutine move_textures(source,destination)
        type(texture_store),intent(inout) :: source
        type(texture_store),intent(out) :: destination

        call move_alloc(source%items,destination%items)
        call move_alloc(source%cache,destination%cache)
    end subroutine move_textures

    ! Count every level, including the final texel of rectangular or odd-sized images.
    pure integer function image_bytes(dimensions) result(bytes)
        integer,intent(in) :: dimensions(2)
        integer :: dims(2)

        bytes=0
        dims=dimensions
        do
            bytes=bytes+4*product(dims)
            if(all(dims==1))exit
            dims=(dims+1)/2
        end do
    end function image_bytes

    subroutine load_texture(path,image,error)
        character(*),intent(in) :: path
        class(raster_texture),intent(out) :: image
        character(:),allocatable,intent(out) :: error
        integer :: status

        call decode_texture(path,len_trim(path),.true.,store_bytes,image,error)
        if(len(error)/=0)return
        select type(image)
        type is(texture_import)
            ! Large new imports can be displayed before compression. The worker
            ! owns a bounded copy of just the base level until the second pass.
            if(size(image%pixels)>512**2)then
                image%backup%fingerprint=fingerprint(image%pixels)
                allocate(image%snapshot,source=image%pixels,stat=status)
                if(status==0)return
            end if
            call cache_png(image%pixels,image%backup,max_file)
        end select
    end subroutine load_texture

    ! Copy at most one candidate. The worker must not retain an address in
    ! the store, since Undo, tab changes and project close may all move it.
    logical function stage_texture_match(store,image) result(found)
        type(texture_store),intent(in) :: store
        type(texture_import),intent(inout) :: image
        integer :: i,status

        found=.false.
        if(.not.allocated(image%snapshot))return
        do i=1,texture_count(store)
            if(allocated(store%items(i)%pixels))cycle
            associate(entry=>store%cache(i))
                if(entry%fingerprint/=image%backup%fingerprint.or.any(entry%dims/=shape(image%pixels)))cycle
                if(.not.allocated(entry%png))cycle
                allocate(image%backup%png,source=entry%png,stat=status)
                if(status/=0)return
                deallocate(image%snapshot)
                image%backup%dims=entry%dims
                image%backup%bytes=entry%bytes
                found=.true.
                return
            end associate
        end do
    end function

    ! Decoding the existing PNG is much cheaper than encoding a large image.
    ! Never deduplicate on dimensions or fingerprint alone.
    subroutine verify_texture_match(image)
        type(texture_import),intent(inout) :: image
        character(:),allocatable :: error

        if(matches_png(image%backup,image%pixels,error))return
        deallocate(image%backup%png)
        call cache_png(image%pixels,image%backup,max_file)
    end subroutine

    logical function backup_pending(image)
        type(texture_import),intent(in) :: image
        backup_pending=image%destination>0
    end function

    ! Only a referenced image needs a backup before saving. Unpublished
    ! imports and images detached by Undo are absent from this list.
    pure logical function uses_pending_texture(store,ids) result(pending)
        type(texture_store),intent(in) :: store
        integer,intent(in) :: ids(:)
        integer :: i,id

        pending=.false.
        do i=1,size(ids)
            id=ids(i)
            if(id<1.or.id>texture_count(store))cycle
            pending=store%cache(id)%pending
            if(pending)return
        end do
    end function

    subroutine compress_import(image)
        type(texture_import),intent(inout) :: image

        if(.not.allocated(image%snapshot))return
        call cache_png(image%snapshot,image%backup,max_file,consume_snapshot=.true.)
    end subroutine

    ! A save may borrow the completed worker's PNG before final collection.
    ! Under cache pressure collecting first would evict it and encode it twice.
    ! The worker has stopped and ownership moves without copying the bytes.
    subroutine stage_import_backup(store,image,used)
        type(texture_store),intent(inout) :: store
        type(texture_import),intent(inout) :: image
        logical,optional,intent(in) :: used(:)
        integer :: id

        id=image%destination
        if(id<=0.or.id>texture_count(store))return
        if(present(used))then
            if(id>size(used))return
        end if
        associate(entry=>store%cache(id))
            if(.not.entry%pending.or.entry%fingerprint/=image%backup%fingerprint)return
            if(allocated(image%backup%png))then
                if(size(image%backup%png)<=entry%bytes+texture_space(store))call move_alloc(image%backup%png,entry%png)
            end if
            ! Keep the pending slot pinned until the save succeeds or fails.
            if(.not.present(used))return
            image%destination=0
            entry%pending=.false.
            if(.not.allocated(entry%png))return
            if(.not.used(id))store%items(id)=raster_texture()
        end associate
        call trim_backups(store)
    end subroutine stage_import_backup

    ! Borrow the validated opaque ARGB32 buffer. On success the caller owns
    ! the Qt handle and must release it after consuming the pixels.
    subroutine decode_pixels(source,length,from_file,available,handle,pixels,error)
        integer,intent(in) :: length
        character(kind=c_char),intent(in) :: source(length)
        logical,intent(in) :: from_file
        integer,intent(in) :: available
        type(c_ptr),intent(out) :: handle
        integer(c_int32_t),pointer,contiguous,intent(out) :: pixels(:,:)
        character(:),allocatable,intent(out) :: error
        type(c_ptr) :: data
        integer :: status,w,h

        status=studio_texture_decode(source,length,merge(1,0,from_file),max_file,max_axis, &
            min(max_pixels,available/4),handle,data,w,h)
        select case(status)
        case(0)
            error=''
            if(image_bytes([w,h])>available)then
                call studio_texture_free(handle)
                error=full_message
            else
                call c_f_pointer(data,pixels,[w,h])
            end if
        case(1)
            error='Could not read the texture. Choose a local PNG or JPEG file.'
        case(2)
            error='Use an image up to 64 MiB, 8192 pixels per side and 16 megapixels.'
        case(4)
            error='This image has transparent pixels. Flatten it onto an opaque background first.'
        case default
            error='Choose a valid, still 8-bit PNG or JPEG image.'
        end select
    end subroutine decode_pixels

    subroutine decode_texture(source,length,from_file,available,image,error)
        integer,intent(in) :: length
        character(kind=c_char),intent(in) :: source(length)
        logical,intent(in) :: from_file
        integer,intent(in) :: available
        type(raster_texture),intent(out) :: image
        character(:),allocatable,intent(out) :: error
        type(c_ptr) :: handle
        integer(c_int32_t),pointer,contiguous :: pixels(:,:)
        integer :: status

        call decode_pixels(source,length,from_file,available,handle,pixels,error)
        if(len(error)>0)return
        allocate(image%pixels(size(pixels,1),size(pixels,2)),stat=status)
        if(status==0)image%pixels=iand(pixels,int(z'00ffffff',c_int32_t))
        call studio_texture_free(handle)
        if(status==0)call image%prepare(status)
        if(status/=0)error='Could not prepare the texture. Use a smaller image.'
    end subroutine decode_texture

    ! Compare the candidate in Qt memory. Only the image that actually enters
    ! the store needs its own raster and mip levels.
    logical function matches_png(entry,expected,error) result(matched)
        type(texture_record),intent(in) :: entry
        integer(c_int32_t),contiguous,intent(in) :: expected(:,:)
        character(:),allocatable,intent(out) :: error
        type(c_ptr) :: handle
        integer(c_int32_t),pointer,contiguous :: pixels(:,:)

        matched=.false.
        call decode_pixels(entry%png,size(entry%png),.false.,entry%bytes,handle,pixels,error)
        if(len(error)>0)return
        if(any(shape(pixels)/=entry%dims).or.any(shape(expected)/=entry%dims))then
            error='Could not restore a project texture.'
        else
            matched=all(iand(pixels,int(z'00ffffff',c_int32_t))==expected)
        end if
        call studio_texture_free(handle)
    end function matches_png

    ! A row-weighted sum cheaply excludes unrelated images. Only exact pixel
    ! equality can identify a duplicate, including for permutations in one row.
    pure integer(int64) function fingerprint(pixels) result(value)
        integer(c_int32_t),intent(in) :: pixels(:,:)
        integer :: row

        value=0
        do row=1,size(pixels,2)
            value=value+row*sum(int(pixels(:,row),int64))
        end do
    end function fingerprint

    ! The PNG header of a very small image can cost more than its mip chain.
    pure integer function texture_space(store) result(available)
        type(texture_store),intent(in) :: store
        integer :: i,bytes

        available=store_bytes
        do i=1,texture_count(store)
            associate(entry=>store%cache(i))
                bytes=entry%bytes
                if(allocated(entry%png))bytes=max(bytes,size(entry%png))
                available=available-bytes
            end associate
        end do
    end function texture_space

    ! A previously detached image can reuse its PNG on Redo and Save. Only
    ! spare capacity may hold both representations, and never evict a sole copy.
    ! Numeric mip levels are a disposable cache. Share them between all users
    ! of one ID and never reduce the space available for authored images or Undo.
    subroutine filter_data_maps(store,ids)
        type(texture_store),intent(inout) :: store
        integer,intent(in) :: ids(:)
        logical :: needed(max_assets)
        integer :: i

        needed=.false.
        do i=1,size(ids)
            if(ids(i)>0.and.ids(i)<=max_assets)needed(ids(i))=.true.
        end do
        call trim_backups(store,needed)
    end subroutine filter_data_maps

    subroutine trim_backups(store,needed)
        logical,optional,intent(in) :: needed(:)
        type(texture_store),intent(inout) :: store
        integer :: i,available,extra,j,status
        logical :: keep

        available=texture_space(store)
        do i=texture_count(store),1,-1
            if(.not.allocated(store%items(i)%pixels))cycle
            associate(entry=>store%cache(i))
                if(.not.allocated(entry%png))cycle
                extra=min(entry%bytes,size(entry%png))
                if(extra>available)then
                    deallocate(entry%png)
                else
                    available=available-extra
                end if
            end associate
        end do
        do i=1,texture_count(store)
            associate(image=>store%items(i))
                if(.not.allocated(image%mips))cycle
                if(size(image%mips)==0)cycle
                extra=store%cache(i)%bytes-4*size(image%pixels)
                keep=allocated(image%mips(1)%data)
                if(present(needed))keep=needed(i)
                if(keep.and.extra<=available)then
                    if(.not.allocated(image%mips(1)%data))then
                        call image%prepare_data(status)
                        if(status/=0)cycle
                    end if
                    available=available-extra
                else
                    do j=1,size(image%mips)
                        if(allocated(image%mips(j)%data))deallocate(image%mips(j)%data)
                    end do
                end if
            end associate
        end do
    end subroutine trim_backups

    ! Resident payload only. The undo reservation can be larger.
    pure subroutine texture_storage(store,raster_bytes,png_bytes)
        type(texture_store),intent(in) :: store
        integer,intent(out) :: raster_bytes,png_bytes
        integer :: i

        raster_bytes=0
        png_bytes=0
        do i=1,texture_count(store)
            associate(entry=>store%cache(i))
                if(allocated(store%items(i)%pixels))raster_bytes=raster_bytes+entry%bytes
                if(allocated(entry%png))png_bytes=png_bytes+size(entry%png)
                associate(image=>store%items(i))
                    if(.not.allocated(image%mips))cycle
                    if(size(image%mips)==0)cycle
                    if(allocated(image%mips(1)%data))raster_bytes=raster_bytes+entry%bytes-4*size(image%pixels)
                end associate
            end associate
        end do
    end subroutine texture_storage

    ! Compression is optional. On any failure keep the intact raster.
    subroutine cache_png(pixels,entry,limit,consume_snapshot)
        integer(c_int32_t),allocatable,intent(inout) :: pixels(:,:)
        logical,optional,intent(in) :: consume_snapshot
        type(texture_record),intent(inout) :: entry
        integer,intent(in) :: limit
        integer :: length,status
        character(kind=c_char),pointer :: bytes(:)
        type(c_ptr) :: handle,data

        status=studio_texture_encode(pixels,size(pixels,1),size(pixels,2),handle,data,length)
        ! The import already fingerprinted this snapshot. Release up to 64 MiB
        ! before copying the encoded bytes from Qt into their permanent owner.
        if(present(consume_snapshot))then
            if(consume_snapshot)deallocate(pixels)
        end if
        if(status/=0)return
        if(length>0.and.length<=min(max_file,limit))then
            allocate(entry%png(length),stat=status)
            if(status==0)then
                call c_f_pointer(data,bytes,[length])
                entry%png=bytes
                if(allocated(pixels))entry%fingerprint=fingerprint(pixels)
            end if
        end if
        call studio_texture_free(handle)
    end subroutine cache_png

    subroutine release_textures(store,ids,completed)
        type(texture_import),optional,intent(inout) :: completed
        type(texture_store),intent(inout) :: store
        integer,intent(in) :: ids(:)
        logical :: used(max_assets)
        integer :: i,n,available

        n=texture_count(store)
        if(n==0)return
        used(:n)=.false.
        do i=1,size(ids)
            if(ids(i)==0)cycle
            if(.not.texture_exists(store,ids(i)))return
            used(ids(i))=.true.
        end do
        if(present(completed))then
            call stage_import_backup(store,completed,used(:n))
            return
        end if
        available=texture_space(store)
        do i=1,n
            if(used(i).or..not.allocated(store%items(i)%pixels))cycle
            associate(entry=>store%cache(i),image=>store%items(i))
                if(entry%pending)cycle
                if(.not.allocated(entry%png))then
                    call cache_png(image%pixels,entry,entry%bytes+available)
                    if(.not.allocated(entry%png))cycle
                    available=available-max(0,size(entry%png)-entry%bytes)
                end if
                image=raster_texture()
            end associate
        end do
        call trim_backups(store)
    end subroutine release_textures

    subroutine restore_image(entry,image,error)
        type(texture_record),intent(in) :: entry
        type(raster_texture),intent(out) :: image
        character(:),allocatable,intent(out) :: error

        call decode_texture(entry%png,size(entry%png),.false.,entry%bytes,image,error)
        if(len(error)/=0)return
        if(any(shape(image%pixels)/=entry%dims))error='Could not restore a project texture.'
    end subroutine restore_image

    ! Restore a prospective set of links before publishing it. Existing links
    ! remain drawable until the caller commits and releases the previous set.
    subroutine prepare_textures(store,ids,error)
        type(texture_store),intent(inout) :: store
        integer,intent(in) :: ids(:)
        character(:),allocatable,intent(out) :: error
        logical :: restored(max_assets)
        integer :: i,id,n

        error=''
        n=texture_count(store)
        restored(:n)=.false.
        do i=1,size(ids)
            id=ids(i)
            if(id==0)cycle
            if(.not.texture_exists(store,id))then
                error='A material references a missing project texture.'
                exit
            end if
            if(allocated(store%items(id)%pixels))cycle
            restored(id)=.true.
            call restore_image(store%cache(id),store%items(id),error)
            if(len(error)/=0)exit
        end do
        if(.not.any(restored(:n)))return
        if(len(error)==0)then
            call trim_backups(store)
        else
            do i=1,n
                if(restored(i))store%items(i)=raster_texture()
            end do
        end if
    end subroutine prepare_textures

    ! Compare immutable decoded pixels, independent of file encoding and metadata.
    subroutine inspect_texture(store,image,id,error)
        type(texture_store),intent(in) :: store
        type(raster_texture),intent(in) :: image
        integer,intent(out) :: id
        character(:),allocatable,intent(out) :: error
        integer(int64) :: key
        integer :: dims(2),i

        id=0
        error='Invalid texture pixels.'
        if(.not.allocated(image%pixels))return
        dims=shape(image%pixels)
        if(any(dims<1).or.any(dims>max_axis))return
        if(product(dims)>max_pixels)return
        if(any(iand(image%pixels,int(z'ff000000',c_int32_t))/=0))return
        key=-1
        do i=1,texture_count(store)
            if(any(store%cache(i)%dims/=dims))cycle
            if(allocated(store%items(i)%pixels))then
                if(any(store%items(i)%pixels/=image%pixels))cycle
            else
                if(key<0)key=fingerprint(image%pixels)
                if(store%cache(i)%fingerprint/=key)cycle
                if(.not.matches_png(store%cache(i),image%pixels,error))then
                    if(len(error)/=0)return
                    cycle
                end if
            end if
            id=i
            error=''
            return
        end do
        if(texture_count(store)>=max_assets.or.image_bytes(dims)>texture_space(store))then
            error=full_message
            return
        end if
        error=''
    end subroutine inspect_texture

    subroutine intern_texture(store,image,id,error)
        type(texture_store),intent(inout) :: store
        class(raster_texture),intent(inout) :: image
        integer,intent(out) :: id
        character(:),allocatable,intent(out) :: error

        integer :: i

        ! A byte-for-byte match of two sanitized PNGs proves identical pixels.
        ! Revive a dormant ID from the worker arrays without decoding it again.
        select type(image)
        type is(texture_import)
            if(allocated(image%backup%png))then
                do i=1,texture_count(store)
                    if(allocated(store%items(i)%pixels))cycle
                    associate(entry=>store%cache(i))
                        if(.not.allocated(entry%png))cycle
                        if(image%backup%fingerprint/=entry%fingerprint)cycle
                        if(size(entry%png)/=size(image%backup%png))cycle
                        if(any(entry%png/=image%backup%png))cycle
                    end associate
                    call move_texture(image%raster_texture,store%items(i))
                    deallocate(image%backup%png)
                    call trim_backups(store)
                    id=i
                    error=''
                    return
                end do
            end if
        end select
        ! Other encodings and direct callers still compare the decoded pixels.
        call inspect_texture(store,image,id,error)
        if(len(error)/=0)return
        if(id/=0)then
            if(allocated(store%items(id)%pixels))return
        end if
        call install_texture(store,image,id,error)
    end subroutine intern_texture

    subroutine copy_texture(store,source,id,error)
        type(texture_store),intent(inout) :: store
        type(raster_texture),intent(in) :: source
        integer,intent(out) :: id
        character(:),allocatable,intent(out) :: error
        type(raster_texture) :: image
        integer :: status

        call inspect_texture(store,source,id,error)
        if(len(error)/=0)return
        if(id/=0)then
            if(allocated(store%items(id)%pixels))return
        end if
        allocate(image%pixels,source=source%pixels,stat=status)
        if(status/=0)then
            id=0
            error=full_message
            return
        end if
        call install_texture(store,image,id,error)
    end subroutine copy_texture

    ! Either revive a verified dormant slot or append a new immutable image.
    subroutine install_texture(store,image,id,error)
        type(texture_store),intent(inout) :: store
        class(raster_texture),intent(inout) :: image
        integer,intent(inout) :: id
        character(:),allocatable,intent(out) :: error
        integer :: status

        error=full_message
        if(.not.allocated(image%mips))then
            call image%prepare(status)
            if(status/=0)then
                id=0
                return
            end if
        end if
        if(id/=0)then
            call move_texture(image,store%items(id))
            call trim_backups(store)
            error=''
            return
        end if
        call resize_store(store,texture_count(store)+1,status)
        if(status/=0)return
        id=texture_count(store)
        call move_texture(image,store%items(id))
        store%cache(id)%dims=shape(store%items(id)%pixels)
        store%cache(id)%bytes=image_bytes(store%cache(id)%dims)
        select type(image)
        type is(texture_import)
            call move_alloc(image%backup%png,store%cache(id)%png)
            store%cache(id)%fingerprint=image%backup%fingerprint
            if(allocated(image%snapshot))then
                store%cache(id)%pending=.true.
                image%destination=id
            end if
        end select
        call trim_backups(store)
        error=''
    end subroutine install_texture

    subroutine resize_store(store,n,status)
        type(texture_store),intent(inout) :: store
        integer,intent(in) :: n
        integer,intent(out) :: status
        type(texture_store) :: resized
        integer :: i

        allocate(resized%items(n),stat=status)
        if(status/=0)return
        allocate(resized%cache(n),stat=status)
        if(status/=0)return
        do i=1,min(n,texture_count(store))
            call move_texture(store%items(i),resized%items(i))
            resized%cache(i)%dims=store%cache(i)%dims
            resized%cache(i)%bytes=store%cache(i)%bytes
            resized%cache(i)%fingerprint=store%cache(i)%fingerprint
            resized%cache(i)%pending=store%cache(i)%pending
            call move_alloc(store%cache(i)%png,resized%cache(i)%png)
        end do
        call move_textures(resized,store)
    end subroutine resize_store

    subroutine truncate_textures(store,n)
        type(texture_store),intent(inout) :: store
        integer,intent(in) :: n
        integer :: status

        if(n<0.or.n>=texture_count(store))return
        if(n==0)then
            deallocate(store%items,store%cache)
        else
            call resize_store(store,n,status)
        end if
    end subroutine truncate_textures

    ! Only referenced images are written, in ascending source-ID order.
    subroutine write_textures(unit,store,used,status)
        integer,intent(in) :: unit
        type(texture_store),intent(in) :: store
        logical,intent(in) :: used(:)
        integer,intent(out) :: status
        integer :: i,length,encoded_left
        character(kind=c_char),pointer :: bytes(:)
        type(c_ptr) :: handle,data

        status=1
        if(size(used)/=texture_count(store))return
        write(unit,iostat=status)count(used)
        if(status/=0)return
        encoded_left=store_bytes
        do i=1,size(used)
            if(.not.used(i))cycle
            status=1
            if(.not.texture_exists(store,i))return
            if(allocated(store%cache(i)%png))then
                length=size(store%cache(i)%png)
                if(length>encoded_left)return
                encoded_left=encoded_left-length
                write(unit,iostat=status)length,store%cache(i)%png
                if(status/=0)return
                cycle
            end if
            associate(p=>store%items(i)%pixels)
                status=studio_texture_encode(p,size(p,1),size(p,2),handle,data,length)
            end associate
            if(status/=0)return
            status=1
            if(length>0.and.length<=min(max_file,encoded_left))then
                encoded_left=encoded_left-length
                call c_f_pointer(data,bytes,[length])
                write(unit,iostat=status)length,bytes
            end if
            call studio_texture_free(handle)
            if(status/=0)return
        end do
    end subroutine write_textures

    subroutine read_textures(unit,store,status)
        integer,intent(in) :: unit
        type(texture_store),intent(inout) :: store
        integer,intent(out) :: status
        type(texture_store) :: loaded
        character(:),allocatable :: bytes,error
        integer :: n,i,length,available,encoded_left

        read(unit,iostat=status)n
        if(status/=0)return
        status=1
        if(n<0.or.n>max_assets)return
        call resize_store(loaded,n,status)
        if(status/=0)return
        ! Bound compressed input separately. Metadata and padding do not count as pixels.
        encoded_left=store_bytes
        available=store_bytes
        do i=1,n
            read(unit,iostat=status)length
            if(status/=0)return
            status=1
            if(length<1.or.length>min(max_file,encoded_left))return
            if(length>remaining_file_units(unit))return
            encoded_left=encoded_left-length
            allocate(character(length)::bytes,stat=status)
            if(status/=0)return
            read(unit,iostat=status)bytes
            if(status/=0)return
            call decode_texture(bytes,length,.false.,available,loaded%items(i),error)
            deallocate(bytes)
            status=1
            if(len(error)/=0)return
            loaded%cache(i)%dims=shape(loaded%items(i)%pixels)
            loaded%cache(i)%bytes=image_bytes(loaded%cache(i)%dims)
            available=available-loaded%cache(i)%bytes
        end do
        call move_textures(loaded,store)
        status=0
    end subroutine read_textures

end module studio_textures
