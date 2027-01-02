module forcad_studio_preferences
    use forcad_studio_view_options, only: view_options_t,view_fields,option_valid,personal_options
    use, intrinsic :: iso_c_binding, only: c_int
    use forcad_studio_platform_files, only: file_metadata,inspect_path,is_regular_file,create_private_file, &
        current_directory,close_file,restrict_file
    use forcad_studio_sampling_policy, only: quality_settings_t
    use forcad_studio_commands, only: workspace_panels
    use, intrinsic :: iso_fortran_env, only: error_unit
    use qt_core_classes, only: QSettings, QSettings_NoError
    use forcad_studio_storage_paths, only: studio_application_directory
    implicit none(type, external)
    private
    public :: workspace_preferences_t, read_preferences, write_preferences, clear_preferences

    public :: application_settings

    character(*), parameter :: settings_group='workspace-v1'

    type :: workspace_preferences_t
        type(view_options_t) :: options
        type(quality_settings_t) :: viewport_quality
        logical :: visible_panels(size(workspace_panels))=.true., focused=.false.
        character(:), allocatable :: window_geometry
        integer :: columns(3)=[264,1041,342], center_rows(2)=[488,293]
    end type workspace_preferences_t
contains
    function application_settings() result(settings)
        type(QSettings) :: settings
        character(:),allocatable :: folder,path
        type(file_metadata) :: metadata
        integer(c_int) :: file,closed

        folder=studio_application_directory()
        settings=QSettings('')
        if(len(folder)==0)return
        path=folder//'/studio.ini'
        if(.not.inspect_path(path,metadata))then
            file=create_private_file(current_directory,path)
            if(file>=0)closed=close_file(file)
            if(.not.inspect_path(path,metadata))return
        end if
        if(.not.is_regular_file(metadata).or.metadata%owned/=1.or.metadata%links/=1)return
        if(metadata%is_private/=1)then
            if(restrict_file(path)/=0)return
        end if
        call settings%delete()
        settings=QSettings(path)
    end function application_settings

    function open_settings(file_name) result(settings)
        character(*), optional, intent(in) :: file_name
        type(QSettings) :: settings

        if(present(file_name))then
            settings=QSettings(file_name)
        else
            settings=application_settings()
        end if
        call settings%beginGroup(settings_group)
    end function open_settings

    function item_key(prefix,position) result(key)
        character(*), intent(in) :: prefix
        integer, intent(in) :: position
        character(:), allocatable :: key
        character(12) :: number

        write(number,'(i0)')position
        key=prefix//'/'//trim(number)
    end function item_key

    subroutine read_preferences(values,restored,file_name)
        type(workspace_preferences_t), intent(out) :: values
        logical, intent(out) :: restored
        character(*), optional, intent(in) :: file_name
        type(QSettings) :: settings
        integer :: i,key
        type(quality_settings_t) :: defaults

        settings=open_settings(file_name)
        restored=settings%intValue('version',0)==1
        if(restored)then
            do i=1,size(personal_options)
                key=personal_options(i)
                associate(value=>values%options%value(key))
                    value=settings%doubleValue('viewport/'//trim(view_fields(key)%key),view_fields(key)%initial)
                    if(.not.option_valid(key,value))value=view_fields(key)%initial
                end associate
            end do
            associate(q=>values%viewport_quality)
                q%auto_fps=settings%boolValue('auto-fps',q%auto_fps)
                q%target_fps=settings%doubleValue('target-fps',q%target_fps)
                if(.not.q%valid())q%target_fps=defaults%target_fps
            end associate
            values%focused=settings%boolValue('focused',values%focused)
            do i=1,size(workspace_panels)
                values%visible_panels(i)=settings%boolValue(item_key('panels',workspace_panels(i)),.true.)
            end do
            if(settings%contains('geometry'))values%window_geometry=settings%stringValue('geometry')
            call read_sizes(settings,'columns',values%columns,[1,2,3])
            call read_sizes(settings,'center',values%center_rows,[1,2])
        end if
        call settings%delete()
    end subroutine read_preferences

    subroutine read_sizes(settings,prefix,sizes,keys)
        type(QSettings), intent(in) :: settings
        character(*), intent(in) :: prefix
        integer, intent(inout) :: sizes(:)
        integer, intent(in) :: keys(:)
        integer :: i,saved_size

        do i=1,size(keys)
            saved_size=settings%intValue(item_key(prefix,keys(i)),sizes(i))
            if(saved_size>=1.and.saved_size<=10000)sizes(i)=saved_size
        end do
    end subroutine read_sizes

    subroutine write_preferences(values,file_name)
        type(workspace_preferences_t), intent(in) :: values
        character(*), optional, intent(in) :: file_name
        type(QSettings) :: settings
        integer :: i,key

        settings=open_settings(file_name)
        ! Replace just this group so project fields cannot linger alongside personal controls.
        call settings%remove('')
        call settings%setValue('version',1)
        if(allocated(values%window_geometry))call settings%setValue('geometry',values%window_geometry)
        do i=1,size(personal_options)
            key=personal_options(i)
            call settings%setValue('viewport/'//trim(view_fields(key)%key),values%options%value(key))
        end do
        call settings%setValue('auto-fps',values%viewport_quality%auto_fps)
        call settings%setValue('target-fps',values%viewport_quality%target_fps)
        call settings%setValue('focused',values%focused)
        do i=1,size(workspace_panels)
            call settings%setValue(item_key('panels',workspace_panels(i)),values%visible_panels(i))
        end do
        call write_sizes(settings,'columns',values%columns,[1,2,3])
        call write_sizes(settings,'center',values%center_rows,[1,2])
        call settings%sync()
        if(settings%status()/=QSettings_NoError)write(error_unit,'(a)')'Could not save ForCAD workspace preferences.'
        call settings%delete()
    end subroutine write_preferences

    subroutine write_sizes(settings,prefix,sizes,keys)
        type(QSettings), intent(in) :: settings
        character(*), intent(in) :: prefix
        integer, intent(in) :: sizes(:),keys(:)
        integer :: i

        do i=1,size(sizes)
            if(sizes(i)>0)call settings%setValue(item_key(prefix,keys(i)),sizes(i))
        end do
    end subroutine write_sizes

    subroutine clear_preferences()
        type(QSettings) :: settings

        settings=open_settings()
        call settings%remove('')
        call settings%sync()
        if(settings%status()/=QSettings_NoError)write(error_unit,'(a)')'Could not clear ForCAD workspace preferences.'
        call settings%delete()
    end subroutine clear_preferences
end module forcad_studio_preferences
