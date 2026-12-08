! Named camera and display bookmarks are saved in Studio's private settings,
! keyed by saved project path. They do not dirty geometry or enter model Undo.
module studio_review_views
    use, intrinsic :: iso_c_binding, only: c_double
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
    use qt_core_classes, only: QSettings,QSettings_NoError
    use studio_commands, only: viewport_layer_count,default_viewport_layers,viewport_shaded,viewport_wireframe, &
        quality_fast,quality_balanced,quality_presentation
    implicit none(type,external)
    private
    public :: review_view_t,review_slot_count,read_review_view,write_review_view,delete_review_view
    integer,parameter :: review_slot_count=8
    character(*),parameter :: hex='0123456789abcdef'
    type :: review_view_t
        character(:),allocatable :: name
        real(c_double) :: yaw=0.0_c_double,pitch=0.0_c_double,zoom=1.0_c_double
        real(c_double) :: pan(2)=0.0_c_double,section=0.5_c_double
        integer :: style=viewport_shaded,quality=quality_balanced,mesh_mode=0,section_axis=0
        integer :: layer_axis=3,layer_index=1
        logical :: layers(viewport_layer_count)=default_viewport_layers
        logical :: geometry=.true.,mesh=.true.,knots=.false.,edges=.true.,grid=.true.
        logical :: mesh_only=.false.,mesh_shaded=.true.
    end type review_view_t
contains

    pure function view_key(filename,slot) result(key)
        character(*),intent(in) :: filename
        integer,intent(in) :: slot
        character(:),allocatable :: key,encoded
        character(8) :: number
        integer :: i,byte,hi,lo
        allocate(character(2*len_trim(filename))::encoded)
        do i=1,len_trim(filename)
            byte=iachar(filename(i:i))
            hi=byte/16+1
            lo=mod(byte,16)+1
            encoded(2*i-1:2*i)=hex(hi:hi)//hex(lo:lo)
        end do
        write(number,'(i0)')slot
        key='review-views-v1/'//encoded//'/'//trim(number)
    end function view_key

    pure logical function usable(slot,filename) result(valid)
        integer,intent(in) :: slot
        character(*),intent(in) :: filename
        valid=slot>=1.and.slot<=review_slot_count.and.len_trim(filename)>0
    end function usable

    pure logical function valid_view(view) result(ok)
        type(review_view_t),intent(in) :: view
        ok=.false.
        if(.not.allocated(view%name))return
        if(len_trim(view%name)<1.or.len_trim(view%name)>48.or.index(view%name,achar(0))/=0)return
        if(.not.all(ieee_is_finite([view%yaw,view%pitch,view%zoom,view%pan,view%section])))return
        if(view%zoom<0.01_c_double.or.view%zoom>1000.0_c_double)return
        if(.not.any(view%style==[viewport_shaded,viewport_wireframe]))return
        if(view%quality<quality_fast.or.view%quality>quality_presentation)return
        if(view%mesh_mode<0.or.view%mesh_mode>2.or.view%section_axis<0.or.view%section_axis>3)return
        if(view%layer_axis<1.or.view%layer_axis>3.or.view%layer_index<1)return
        if(view%section<0.0_c_double.or.view%section>1.0_c_double)return
        ok=.true.
    end function valid_view

    subroutine read_review_view(settings,filename,slot,view,found)
        type(QSettings),intent(inout) :: settings
        character(*),intent(in) :: filename
        integer,intent(in) :: slot
        type(review_view_t),intent(out) :: view
        logical,intent(out) :: found
        integer :: mask,i

        found=.false.
        if(.not.usable(slot,filename))return
        call settings%beginGroup(view_key(filename,slot))
        view%name=settings%stringValue('name','')
        view%yaw=settings%doubleValue('yaw',view%yaw)
        view%pitch=settings%doubleValue('pitch',view%pitch)
        view%zoom=settings%doubleValue('zoom',view%zoom)
        view%pan(1)=settings%doubleValue('pan-x',view%pan(1))
        view%pan(2)=settings%doubleValue('pan-y',view%pan(2))
        view%section=settings%doubleValue('section',view%section)
        view%style=settings%intValue('style',view%style)
        view%quality=settings%intValue('quality',view%quality)
        view%mesh_mode=settings%intValue('mesh-mode',view%mesh_mode)
        view%section_axis=settings%intValue('section-axis',view%section_axis)
        view%layer_axis=settings%intValue('layer-axis',view%layer_axis)
        view%layer_index=settings%intValue('layer-index',view%layer_index)
        view%geometry=settings%boolValue('geometry',view%geometry)
        view%mesh=settings%boolValue('mesh',view%mesh)
        view%knots=settings%boolValue('knots',view%knots)
        view%edges=settings%boolValue('edges',view%edges)
        view%grid=settings%boolValue('grid',view%grid)
        view%mesh_only=settings%boolValue('mesh-only',view%mesh_only)
        view%mesh_shaded=settings%boolValue('mesh-shaded',view%mesh_shaded)
        mask=settings%intValue('guide-mask',-1)
        if(mask>=0)then
            do i=1,viewport_layer_count
                view%layers(i)=btest(mask,i-1)
            end do
        end if
        call settings%endGroup()
        found=valid_view(view)
    end subroutine read_review_view

    subroutine write_review_view(settings,filename,slot,view,saved)
        type(QSettings),intent(inout) :: settings
        character(*),intent(in) :: filename
        integer,intent(in) :: slot
        type(review_view_t),intent(in) :: view
        logical,intent(out) :: saved
        integer :: i,mask

        saved=.false.
        if(.not.usable(slot,filename).or..not.valid_view(view))return
        mask=0
        do i=1,viewport_layer_count
            if(view%layers(i))mask=ibset(mask,i-1)
        end do
        call settings%beginGroup(view_key(filename,slot))
        call settings%setValue('name',trim(view%name))
        call settings%setValue('yaw',view%yaw)
        call settings%setValue('pitch',view%pitch)
        call settings%setValue('zoom',view%zoom)
        call settings%setValue('pan-x',view%pan(1))
        call settings%setValue('pan-y',view%pan(2))
        call settings%setValue('section',view%section)
        call settings%setValue('style',view%style)
        call settings%setValue('quality',view%quality)
        call settings%setValue('mesh-mode',view%mesh_mode)
        call settings%setValue('section-axis',view%section_axis)
        call settings%setValue('layer-axis',view%layer_axis)
        call settings%setValue('layer-index',view%layer_index)
        call settings%setValue('geometry',view%geometry)
        call settings%setValue('mesh',view%mesh)
        call settings%setValue('knots',view%knots)
        call settings%setValue('edges',view%edges)
        call settings%setValue('grid',view%grid)
        call settings%setValue('mesh-only',view%mesh_only)
        call settings%setValue('mesh-shaded',view%mesh_shaded)
        call settings%setValue('guide-mask',mask)
        call settings%endGroup()
        call settings%sync()
        saved=settings%status()==QSettings_NoError
    end subroutine write_review_view

    subroutine delete_review_view(settings,filename,slot,removed)
        type(QSettings),intent(inout) :: settings
        character(*),intent(in) :: filename
        integer,intent(in) :: slot
        logical,intent(out) :: removed
        removed=.false.
        if(.not.usable(slot,filename))return
        call settings%remove(view_key(filename,slot))
        call settings%sync()
        removed=settings%status()==QSettings_NoError
    end subroutine delete_review_view
end module studio_review_views

