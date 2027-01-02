module test_studio_textures
    use test_studio_checks, only: require_result, setup_failed
    use, intrinsic :: iso_fortran_env, only: int64
    use forunittest, only: unit_tests
    use qt, only: QImage, QColor
    use forcad_render, only: texture_t => texture
    use forcad_studio_textures, only: texture_store, load_texture, intern_texture, copy_texture, texture_exists, &
        texture_count, truncate_textures, write_textures, read_textures, texture_dimensions, move_textures, &
        prepare_textures, release_textures, texture_import, texture_storage, stage_texture_match, verify_texture_match, &
        backup_pending, compress_import,stage_import_backup,uses_pending_texture
    implicit none(type, external)
    private
    integer, parameter, public :: textures_checks = 51
    character(*), parameter :: check_group = 'studio_textures'
    public :: run_textures_tests

contains

    subroutine run_textures_tests(ut, ti, output_dir)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        character(*), intent(in) :: output_dir
        type(QImage) :: image
        type(texture_t) :: texture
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
        if (.not. require_result(ut, ti, check_group, 'Create PNG fixture', &
            image%save(png))) return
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

        call check_worker_texture(ut,ti,png)

        call image%fill(QColor(35, 83, 152))
        if (.not. require_result(ut, ti, check_group, 'Create JPEG fixture', &
            image%save(jpeg))) return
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
        if (.not. require_result(ut, ti, check_group, 'Create alpha fixture', &
            image%save(png))) return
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
        if (.not. require_result(ut, ti, check_group, 'Create size fixture', &
            image%save(png))) return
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
        call check_save_backups(ut,ti,png)
        call check_large_import(ut,ti,png)
    end subroutine run_textures_tests

    subroutine check_save_backups(ut,ti,path)
        type(unit_tests),intent(inout) :: ut
        integer,intent(inout) :: ti
        character(*),intent(in) :: path
        type(texture_import) :: pending
        type(texture_store) :: store,loaded
        type(QImage) :: image
        character(:),allocatable :: error
        integer :: i,id,unit,status
        integer(int64) :: raster,backup,previous
        logical :: ok

        ! Three linked images, with only the final compression awaiting collection.
        do i=1,3
            image=QImage(769,513)
            call image%fill(QColor(i*60,83,152))
            if (.not. require_result(ut, ti, check_group, 'Create PNG fixture', &
                image%save(path))) return
            call image%delete()
            call load_texture(path,pending,error)
            if (setup_failed(ut, ti, check_group, error)) return
            call intern_texture(store,pending,id,error)
            if (setup_failed(ut, ti, check_group, error)) return
            if (.not. require_result(ut, ti, check_group, 'Verify distinct image', &
                id == i)) return
            call compress_import(pending)
            if(i<3)call release_textures(store,[1,i],pending)
        end do
        call texture_storage(store,raster,previous)
        call stage_import_backup(store,pending)
        call texture_storage(store,raster,backup)
        ok=backup>previous.and.previous>0.and.uses_pending_texture(store,[3]).and..not.uses_pending_texture(store,[1,2])
        open(newunit=unit,status='scratch',access='stream',form='unformatted')
        call write_textures(unit,store,[.true.,.true.,.true.],status)
        rewind(unit)
        if(status==0)call read_textures(unit,loaded,status)
        close(unit)
        ok=ok.and.status==0.and.texture_count(loaded)==3
        if(ok)then
            do i=1,3
                ok=ok.and.all(loaded%items(i)%pixels==store%items(i)%pixels)
            end do
        end if
        call ut%test(ti)%check(name='Save preserves pending PNG and two backups pixel for pixel', &
            group='studio_textures',res=ok,expected=.true.)
        ti=ti+1

        call release_textures(store,[1,2,3],pending)
        call texture_storage(store,raster,previous)
        ok=previous==backup.and..not.backup_pending(pending).and..not.uses_pending_texture(store,[1,2,3])
        call release_textures(store,[1,2])
        call prepare_textures(store,[1,2,3],error)
        ok=ok.and.len(error)==0.and.allocated(store%items(3)%pixels)
        if(ok)ok=all(loaded%items(3)%pixels==store%items(3)%pixels)
        call ut%test(ti)%check(name='Post-save unpin keeps backup available for Undo and Redo', &
            group='studio_textures',res=ok,expected=.true.)
        ti=ti+1
    end subroutine check_save_backups

    subroutine check_large_import(ut,ti,path)
        type(unit_tests),intent(inout) :: ut
        integer,intent(inout) :: ti
        character(*),intent(in) :: path
        type(texture_import) :: pending
        type(texture_store) :: store,parked
        type(QImage) :: image
        character(:),allocatable :: error
        integer :: id,unit,status
        integer(int64) :: raster,backup
        logical :: ok

        image=QImage(769,513)
        call image%fill(QColor(35,83,152))
        if (.not. require_result(ut, ti, check_group, 'Create large PNG fixture', &
            image%save(path))) return
        call image%delete()
        call load_texture(path,pending,error)
        if (setup_failed(ut, ti, check_group, error)) return
        call intern_texture(store,pending,id,error)
        if (setup_failed(ut, ti, check_group, error)) return
        call texture_storage(store,raster,backup)
        ok=backup_pending(pending).and.raster>0.and.backup==0
        open(newunit=unit,status='scratch',access='stream',form='unformatted')
        call write_textures(unit,store,[.true.],status)
        rewind(unit)
        if(status==0)call read_textures(unit,parked,status)
        close(unit)
        ok=ok.and.status==0.and.texture_count(parked)==1.and.backup_pending(pending)
        if(ok)ok=all(texture_dimensions(parked,1)==[769,513]).and.allocated(parked%items(1)%mips)
        if(ok)ok=all(parked%items(1)%pixels==store%items(id)%pixels)
        call ut%test(ti)%check(name='Pending image save reopens losslessly and keeps the job', &
            group='studio_textures',res=ok,expected=.true.)
        ti=ti+1
        call release_textures(store,[integer::])
        call ut%test(ti)%check(name='Early Undo keeps decoded pixels until compression finishes', &
            group='studio_textures',res=backup_pending(pending).and.allocated(store%items(id)%pixels),expected=.true.)
        ti=ti+1
        call move_textures(store,parked)
        call compress_import(pending)
        call release_textures(store,[integer::],pending)
        ok=backup_pending(pending).and.texture_count(store)==0
        call release_textures(parked,[integer::],pending)
        call ut%test(ti)%check(name='A backup follows its pending image through tab changes', &
            group='studio_textures',res=ok.and..not.backup_pending(pending),expected=.true.)
        ti=ti+1
        call move_textures(parked,store)
        call texture_storage(store,raster,backup)
        ok=raster==0.and.backup>0.and..not.backup_pending(pending)
        call load_texture(path,pending,error)
        if (setup_failed(ut, ti, check_group, error)) return
        if (.not. require_result(ut, ti, check_group, 'Verify cached image candidate', &
            stage_texture_match(store,pending))) return
        call verify_texture_match(pending)
        call intern_texture(store,pending,id,error)
        if (setup_failed(ut, ti, check_group, error)) return
        call ut%test(ti)%check(name='Large reimport reuses its slot without another pending backup', &
            group='studio_textures',res=ok.and.id==1.and..not.backup_pending(pending).and.texture_count(store)==1,expected=.true.)
        ti=ti+1
        ! Same dimensions and row sums, different pixel values.
        call release_textures(store,[integer::])
        image=QImage(769,513)
        call image%fill(QColor(35,83,152))
        call image%setPixelColor(0,0,QColor(35,83,153))
        call image%setPixelColor(1,0,QColor(35,83,151))
        if (.not. require_result(ut, ti, check_group, 'Create alternate PNG fixture', &
            image%save(path))) return
        call image%delete()
        call load_texture(path,pending,error)
        if (setup_failed(ut, ti, check_group, error)) return
        if (.not. require_result(ut, ti, check_group, 'Verify matching fingerprint', &
            stage_texture_match(store,pending))) return
        call verify_texture_match(pending)
        call intern_texture(store,pending,id,error)
        if (setup_failed(ut, ti, check_group, error)) return
        call ut%test(ti)%check(name='A fingerprint collision never substitutes different image pixels', &
            group='studio_textures',res=id==2.and.store%items(id)%pixels(1,1)==int(z'235399'),expected=.true.)
        ti=ti+1
        call release_textures(store,[integer::])
        call load_texture(path,pending,error)
        if (setup_failed(ut, ti, check_group, error)) return
        if (.not. require_result(ut, ti, check_group, 'Verify first fingerprint candidate', &
            stage_texture_match(store,pending))) return
        call verify_texture_match(pending)
        call intern_texture(store,pending,id,error)
        ok=len(error)==0.and.id==2.and.texture_count(store)==2.and..not.allocated(store%items(1)%pixels)
        if(ok)ok=allocated(store%items(id)%mips).and.store%items(id)%pixels(2,1)==int(z'235397')
        call ut%test(ti)%check(name='Duplicate revives only the second matching image on collision', &
            group='studio_textures',res=ok,expected=.true.)
        ti=ti+1
        open(newunit=unit,file=path,status='old')
        close(unit,status='delete')
    end subroutine check_large_import

    subroutine check_worker_texture(ut,ti,path)
        type(unit_tests),intent(inout) :: ut
        integer,intent(inout) :: ti
        character(*),intent(in) :: path
        type(texture_import) :: pending
        type(texture_store) :: store
        type(texture_t) :: tile
        character(:),allocatable :: error
        integer :: id,status
        integer(int64) :: raster,encoded,backup
        logical :: ok

        call load_texture(path,pending,error)
        if (setup_failed(ut, ti, check_group, error)) return
        call intern_texture(store,pending,id,error)
        if (setup_failed(ut, ti, check_group, error)) return
        call texture_storage(store,raster,backup)
        ok=id==1.and..not.allocated(pending%pixels).and.raster==36.and.backup>0
        call ut%test(ti)%check(name="Import publishes prepared levels and sanitized backup together", &
            group="studio_textures",res=ok,expected=.true.)
        ti=ti+1

        allocate(tile%pixels(4,4))
        tile%pixels=0
        tile%pixels(:2,:2)=int(z'ff0000')
        tile%pixels(3:,:2)=int(z'00ff00')
        tile%pixels(:2,3:)=int(z'0000ff')
        tile%pixels(3:,3:)=int(z'ffffff')
        call tile%prepare(status)
        if (.not. require_result(ut, ti, check_group, 'Prepare a test texture', &
            status == 0)) return
        ok=all(tile%mips(1)%pixels==tile%pixels(1:4:2,1:4:2)).and.tile%mips(2)%pixels(1,1)==int(z'bcbcbc')
        call ut%test(ti)%check(name="Even mip levels keep pixel order and average in linear light", &
            group="studio_textures",res=ok,expected=.true.)
        ti=ti+1

        call intern_texture(store,tile,id,error)
        if (setup_failed(ut, ti, check_group, error)) return
        call release_textures(store,[0,2,2])
        call texture_storage(store,raster,encoded)
        ok=id==2.and.raster==84.and.encoded==backup.and..not.allocated(store%items(1)%pixels)
        call ut%test(ti)%check(name="Detach leaves the other image and existing backup", &
            group="studio_textures",res=ok,expected=.true.)
        ti=ti+1

        call load_texture(path,pending,error)
        if (setup_failed(ut, ti, check_group, error)) return
        call intern_texture(store,pending,id,error)
        call texture_storage(store,raster,encoded)
        ok=len(error)==0.and.id==1.and.texture_count(store)==2.and..not.allocated(pending%pixels).and. &
            .not.allocated(pending%mips).and.raster==120.and.encoded==backup
        if(ok)ok=store%items(1)%pixels(3,1)==int(z'ff0000').and.store%items(1)%pixels(1,2)==int(z'00ff00').and. &
            size(store%items(1)%mips)==2.and.store%items(2)%mips(2)%pixels(1,1)==int(z'bcbcbc')
        call ut%test(ti)%check(name="Reimport revives a dormant ID with worker pixels and mip levels", &
            group="studio_textures",res=ok,expected=.true.)
        ti=ti+1
    end subroutine check_worker_texture

    subroutine check_texture_cache(ut,ti)
        type(unit_tests),intent(inout) :: ut
        integer,intent(inout) :: ti
        type(texture_store) :: store,other
        type(texture_t) :: image
        character(:),allocatable :: error
        integer :: i,id,unit,status
        logical :: ok,used(1025)

        allocate(image%pixels,source=reshape([11,22,33,44,55,66],[3,2]))
        call copy_texture(store,image,id,error)
        if (setup_failed(ut, ti, check_group, error)) return
        image%pixels(1,1)=99
        call copy_texture(store,image,id,error)
        if (setup_failed(ut, ti, check_group, error)) return
        call release_textures(store,[0,2,2])
        ok=texture_exists(store,1).and.all(texture_dimensions(store,1)==[3,2]).and. &
            .not.allocated(store%items(1)%pixels).and..not.allocated(store%items(1)%mips).and. &
            allocated(store%items(2)%pixels).and.allocated(store%items(2)%mips)
        call ut%test(ti)%check(name="Detach frees raster while preserving ID, size and other images", &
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
        call ut%test(ti)%check(name="Collision keeps distinct pixels and rollback retains dormant ID", &
            group="studio_textures",res=ok.and.texture_count(store)==2.and.texture_exists(store,1),expected=.true.)
        ti=ti+1

        image%pixels=reshape([11,22,33,44,55,66],[3,2])
        call copy_texture(store,image,id,error)
        ok=len(error)==0.and.id==1.and.texture_count(store)==2.and.allocated(store%items(1)%pixels)
        if(ok)ok=all(store%items(1)%pixels==image%pixels).and.allocated(store%items(1)%mips)
        call ut%test(ti)%check(name="Cross-project reuse restores an exact dormant ID", &
            group="studio_textures",res=ok,expected=.true.)
        ti=ti+1

        call release_textures(store,[integer::])
        call move_textures(store,other)
        call prepare_textures(other,[1,0,1,2],error)
        ok=len(error)==0.and.texture_count(store)==0.and.texture_count(other)==2
        if(ok)ok=allocated(other%items(1)%pixels).and.allocated(other%items(1)%mips).and.allocated(other%items(2)%pixels)
        if(ok)ok=all(other%items(1)%pixels==image%pixels).and.size(other%items(1)%mips)==2.and.other%items(2)%pixels(1,1)==99
        call ut%test(ti)%check(name="Store move keeps dormant images and restores mips once per ID", &
            group="studio_textures",res=ok,expected=.true.)
        ti=ti+1

        open(newunit=unit,status='scratch',access='stream',form='unformatted')
        call write_textures(unit,other,[.true.,.false.],status)
        rewind(unit)
        if(status==0)call read_textures(unit,store,status)
        close(unit)
        ok=status==0.and.texture_count(store)==1
        if(ok)ok=all(store%items(1)%pixels==image%pixels)
        call ut%test(ti)%check(name="Saving a restored image embeds a lossless PNG in its own slot", &
            group="studio_textures",res=ok,expected=.true.)
        ti=ti+1

        call release_textures(store,[integer::])
        do i=2,1024
            image%pixels=reshape([i],[1,1])
            call copy_texture(store,image,id,error)
            if (setup_failed(ut, ti, check_group, error)) return
        end do
        image%pixels=1025
        call intern_texture(store,image,id,error)
        ok=len(error)==0.and.id==1025.and.texture_count(store)==1025.and..not.allocated(store%items(1)%pixels)
        image%pixels=reshape([11,22,33,44,55,66],[3,2])
        call intern_texture(store,image,id,error)
        call ut%test(ti)%check(name="Over 1024 images retain IDs and reuse the first dormant image", &
            group="studio_textures",res=ok.and.len(error)==0.and.id==1.and.allocated(store%items(1)%pixels),expected=.true.)
        ti=ti+1

        used=.true.
        open(newunit=unit,status='scratch',access='stream',form='unformatted')
        call write_textures(unit,store,used,status)
        rewind(unit)
        if(status==0)call read_textures(unit,other,status)
        close(unit)
        ok=status==0.and.texture_count(other)==size(used)
        if(ok)ok=all(other%items(1)%pixels==store%items(1)%pixels).and.other%items(1025)%pixels(1,1)==1025
        call ut%test(ti)%check(name="Over 1024 linked texture slots survive reopening", &
            group="studio_textures",res=ok,expected=.true.)
        ti=ti+1

        call truncate_textures(store,1024)
        image%pixels=reshape([2049],[1,1])
        call intern_texture(store,image,id,error)
        ok=len(error)==0.and.id==1025.and.texture_count(store)==1025
        if(ok)ok=store%items(1025)%pixels(1,1)==2049.and.store%items(1024)%pixels(1,1)==1024
        call ut%test(ti)%check(name="Rollback reuses the last slot without stale pixels or IDs", &
            group="studio_textures",res=ok,expected=.true.)
        ti=ti+1
    end subroutine check_texture_cache

end module test_studio_textures
