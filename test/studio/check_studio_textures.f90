module forcad_test_studio_textures
    use forunittest, only: unit_tests
    use qt, only: QImage, QColor
    use forcad_raster, only: raster_texture
    use studio_textures, only: texture_store, load_texture, intern_texture, copy_texture, texture_exists, &
        texture_count, truncate_textures, write_textures, read_textures, texture_dimensions, move_textures, &
        prepare_textures, release_textures
    implicit none
    private
    public :: run_studio_texture_tests

contains

    subroutine run_studio_texture_tests(ut, ti, output_dir)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        character(*), intent(in) :: output_dir
        type(QImage) :: image
        type(raster_texture) :: texture
        type(texture_store) :: store, other
        character(:),allocatable :: png, jpeg, error
        character(8) :: signature
        integer :: id, unit, status
        logical :: ok

        png = output_dir//'synthetic.png'
        jpeg = output_dir//'synthetic.jpg'
        image = QImage(3, 2)
        call image%fill(QColor(48, 96, 144))
        call image%setPixelColor(2, 0, QColor(255, 0, 0))
        call image%setPixelColor(0, 1, QColor(0, 255, 0))
        if (.not. image%save(png)) error stop 'Cannot create PNG fixture'
        call load_texture(png, texture, error)
        ok = len(error)==0 .and. allocated(texture%pixels) .and. allocated(texture%mips)
        if (ok) ok = all(shape(texture%pixels)==[3,2])
        if (ok) ok = texture%pixels(3,1)==int(z'ff0000') .and. texture%pixels(1,2)==int(z'00ff00') .and. &
            texture%pixels(1,1)==int(z'306090')
        call ut%test(ti)%check(name="PNG preserves RGB channels and top-down orientation", group="studio_textures", &
            res=ok, expected=.true.)
        ti = ti + 1

        call intern_texture(store, texture, id, error)
        call load_texture(png, texture, error)
        call intern_texture(store, texture, id, error)
        call ut%test(ti)%check(name="Identical imports reuse the same pixels", group="studio_textures", &
            res=len(error)==0 .and. id==1 .and. texture_count(store)==1, expected=.true.)
        ti = ti + 1

        call image%fill(QColor(35, 83, 152))
        if (.not. image%save(jpeg)) error stop 'Cannot create JPEG fixture'
        call load_texture(jpeg, texture, error)
        ok = len(error)==0 .and. allocated(texture%pixels)
        if (ok) ok = all(shape(texture%pixels)==[3,2]) .and. all(texture%pixels==texture%pixels(1,1))
        call ut%test(ti)%check(name="JPEG decodes to opaque RGB", group="studio_textures", res=ok, expected=.true.)
        ti = ti + 1

        call intern_texture(store, texture, id, error)
        ok = texture_exists(store,1) .and. texture_exists(store,2) .and. id==2 .and. .not.allocated(texture%pixels)
        call ut%test(ti)%check(name="Distinct imports retain previous slots", group="studio_textures", &
            res=ok, expected=.true.)
        ti = ti + 1

        if (texture_exists(store,1)) call copy_texture(other, store%items(1), id, error)
        ok = texture_exists(other,1) .and. texture_exists(store,1)
        if (ok) ok = all(other%items(1)%pixels==store%items(1)%pixels)
        call ut%test(ti)%check(name="Cross-project copies keep the original", group="studio_textures", &
            res=ok, expected=.true.)
        ti = ti + 1

        open(newunit=unit, status='scratch', access='stream', form='unformatted')
        call write_textures(unit, store, [.false., .true.], status)
        rewind(unit)
        if (status==0) call read_textures(unit, other, status)
        close(unit)
        ok = status==0 .and. texture_count(other)==1 .and. texture_exists(other,1) .and. texture_exists(store,2)
        if (ok) ok = all(other%items(1)%pixels==store%items(2)%pixels) .and. allocated(other%items(1)%mips)
        call ut%test(ti)%check(name="Only used textures round trip losslessly with dense IDs", group="studio_textures", &
            res=ok, expected=.true.)
        ti = ti + 1

        open(newunit=unit, status='scratch', access='stream', form='unformatted')
        write(unit) huge(0)
        rewind(unit)
        call read_textures(unit, other, status)
        close(unit)
        call ut%test(ti)%check(name="Excessive texture counts fail before allocation", group="studio_textures", &
            res=status/=0 .and. texture_exists(other,1), expected=.true.)
        ti = ti + 1

        open(newunit=unit, status='scratch', access='stream', form='unformatted')
        write(unit) 1, 2000, 'short'
        rewind(unit)
        call read_textures(unit, other, status)
        close(unit)
        call ut%test(ti)%check(name="A truncated texture cannot replace a valid store", group="studio_textures", &
            res=status/=0 .and. texture_exists(other,1), expected=.true.)
        ti = ti + 1

        call image%setPixelColor(1, 1, QColor(120, 25, 30, 128))
        if (.not. image%save(png)) error stop 'Cannot create alpha fixture'
        call image%delete()
        call load_texture(png, texture, error)
        call ut%test(ti)%check(name="Transparent pixels need explicit flattening", group="studio_textures", &
            res=index(error,'transparent')>0 .and. .not.allocated(texture%pixels), expected=.true.)
        ti = ti + 1

        open(newunit=unit, file=png, status='old', access='stream', form='unformatted')
        read(unit) signature
        close(unit)
        open(newunit=unit, file=png, status='replace', access='stream', form='unformatted')
        write(unit) signature
        close(unit)
        call load_texture(png, texture, error)
        call ut%test(ti)%check(name="A PNG signature alone is not an image", group="studio_textures", &
            res=len(error)>0, expected=.true.)
        ti = ti + 1

        call load_texture('https://example.invalid/photo.jpg', texture, error)
        call ut%test(ti)%check(name="Texture loading refuses URLs", group="studio_textures", &
            res=len(error)>0, expected=.true.)
        ti = ti + 1

        open(newunit=unit, file=png, status='replace', access='stream', form='unformatted')
        write(unit) '<svg width="500" height="500"/>'
        close(unit)
        call load_texture(png, texture, error)
        call ut%test(ti)%check(name="The extension cannot enable other image codecs", group="studio_textures", &
            res=len(error)>0, expected=.true.)
        ti = ti + 1

        image = QImage(8193, 1)
        call image%fill(QColor(0, 0, 0))
        if (.not. image%save(png)) error stop 'Cannot create size fixture'
        call image%delete()
        call load_texture(png, texture, error)
        call ut%test(ti)%check(name="The per-axis bound applies before decoding", group="studio_textures", &
            res=len(error)>0 .and. .not.allocated(texture%pixels), expected=.true.)
        ti = ti + 1

        call truncate_textures(store, 1)
        ok = texture_exists(store,1) .and. .not.texture_exists(store,2)
        call truncate_textures(store, 0)
        call ut%test(ti)%check(name="Rollback discards newly appended slots only", group="studio_textures", &
            res=ok .and. texture_count(store)==0 .and. texture_exists(other,1), expected=.true.)
        ti = ti + 1
        call check_texture_cache(ut,ti)
    end subroutine run_studio_texture_tests

    subroutine check_texture_cache(ut,ti)
        type(unit_tests),intent(inout) :: ut
        integer,intent(inout) :: ti
        type(texture_store) :: store,other
        type(raster_texture) :: image
        character(:),allocatable :: error
        integer :: i,id,unit,status
        logical :: ok

        image%pixels=reshape([11,22,33,44,55,66],[3,2])
        call copy_texture(store,image,id,error)
        if(len(error)/=0)error stop error
        image%pixels(1,1)=99
        call copy_texture(store,image,id,error)
        if(len(error)/=0)error stop error
        call release_textures(store,[0,2,2])
        ok=texture_exists(store,1).and.all(texture_dimensions(store,1)==[3,2]).and. &
            .not.allocated(store%items(1)%pixels).and..not.allocated(store%items(1)%mips).and. &
            allocated(store%items(2)%pixels).and.allocated(store%items(2)%mips)
        call ut%test(ti)%check(name="Detach releases the raster but preserves the ID, size and other shared images", &
            group="studio_textures",res=ok,expected=.true.)
        ti=ti+1

        call prepare_textures(store,[1,3],error)
        ok=len(error)>0.and..not.allocated(store%items(1)%pixels).and.allocated(store%items(2)%pixels)
        if(ok)ok=all(store%items(2)%pixels==image%pixels)
        call ut%test(ti)%check(name="A missing ID rolls back only the newly restored rasters", &
            group="studio_textures",res=ok,expected=.true.)
        ti=ti+1

        image%pixels(:2,1)=[22,11]
        call intern_texture(store,image,id,error)
        ok=len(error)==0.and.id==3.and..not.allocated(store%items(1)%pixels)
        call truncate_textures(store,2)
        call ut%test(ti)%check(name="A fingerprint collision keeps distinct pixels and rollback preserves the dormant ID", &
            group="studio_textures",res=ok.and.texture_count(store)==2.and.texture_exists(store,1),expected=.true.)
        ti=ti+1

        image%pixels=reshape([11,22,33,44,55,66],[3,2])
        call copy_texture(store,image,id,error)
        ok=len(error)==0.and.id==1.and.texture_count(store)==2.and.allocated(store%items(1)%pixels)
        if(ok)ok=all(store%items(1)%pixels==image%pixels).and.allocated(store%items(1)%mips)
        call ut%test(ti)%check(name="Cross-project reuse restores an exact dormant match without a new ID", &
            group="studio_textures",res=ok,expected=.true.)
        ti=ti+1

        call release_textures(store,[integer::])
        call move_textures(store,other)
        call prepare_textures(other,[1,0,1,2],error)
        ok=len(error)==0.and.texture_count(store)==0.and.texture_count(other)==2
        if(ok)ok=allocated(other%items(1)%pixels).and.allocated(other%items(1)%mips).and.allocated(other%items(2)%pixels)
        if(ok)ok=all(other%items(1)%pixels==image%pixels).and.size(other%items(1)%mips)==2.and.other%items(2)%pixels(1,1)==99
        call ut%test(ti)%check(name="Moving a store preserves dormant images and restores all mip levels once per ID", &
            group="studio_textures",res=ok,expected=.true.)
        ti=ti+1

        open(newunit=unit,status='scratch',access='stream',form='unformatted')
        call write_textures(unit,other,[.true.,.false.],status)
        rewind(unit)
        if(status==0)call read_textures(unit,store,status)
        close(unit)
        ok=status==0.and.texture_count(store)==1
        if(ok)ok=all(store%items(1)%pixels==image%pixels)
        call ut%test(ti)%check(name="Saving a restored image embeds the lossless PNG without extra slots", &
            group="studio_textures",res=ok,expected=.true.)
        ti=ti+1

        call release_textures(store,[integer::])
        do i=2,1024
            image%pixels=reshape([i],[1,1])
            call copy_texture(store,image,id,error)
            if(len(error)/=0)error stop error
        end do
        image%pixels=1025
        call intern_texture(store,image,id,error)
        ok=len(error)>0.and.id==0.and.texture_count(store)==1024.and..not.allocated(store%items(1)%pixels)
        image%pixels=reshape([11,22,33,44,55,66],[3,2])
        call intern_texture(store,image,id,error)
        call ut%test(ti)%check(name="A full store rejects new IDs and still reuses its first dormant image", &
            group="studio_textures",res=ok.and.len(error)==0.and.id==1.and.allocated(store%items(1)%pixels),expected=.true.)
        ti=ti+1
    end subroutine check_texture_cache

end module forcad_test_studio_textures
