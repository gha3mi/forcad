program forcad_studio_app
    use, intrinsic :: iso_fortran_env, only: error_unit
    use forcad_studio, only: application
    implicit none(type, external)

    type(application) :: studio

    call studio%run(command_line=.true.)
    if (.not. studio%err%ok) then
        write(error_unit,'(a)') 'forcad-studio: '//trim(studio%err%get_message())
        stop 1, quiet=.true.
    end if
end program forcad_studio_app
