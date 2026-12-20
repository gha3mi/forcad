module forcad_test_studio_textures
    use forunittest, only: unit_tests
    use qt, only: QImage, QColor
    use forcad_raster, only: raster_texture
    use studio_textures, only: texture_store, load_texture, intern_texture, copy_texture, texture_exists, &
        texture_count, truncate_textures, write_textures, read_textures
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
    end subroutine run_studio_texture_tests

end module forcad_test_studio_textures
