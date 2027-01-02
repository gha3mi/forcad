module forcad_studio_ai_system
    use, intrinsic :: iso_c_binding, only: c_char,c_int,c_int64_t,c_ptr,c_size_t,c_loc,c_null_char
    use forcad_studio_platform_files, only: assistant_platform=>studio_platform,platform_macos,platform_windows
    implicit none(type,external)
    private
    public :: start_agent_worker,poll_agent_worker,close_agent_worker
    public :: append_agent_frame,seek_agent_file,epoch_microseconds,assistant_platform,platform_macos,platform_windows
    public :: set_process_environment,unset_process_environment

    interface
        type(c_ptr) function c_start_agent_worker(program,directory) bind(C,name='studio_agent_start')
            import c_ptr
            implicit none(type,external)
            type(c_ptr),value :: program,directory
        end function c_start_agent_worker

        integer(c_int) function poll_agent_worker(worker,successful) bind(C,name='studio_agent_poll')
            import c_ptr,c_int
            implicit none(type,external)
            type(c_ptr),value :: worker
            integer(c_int),intent(out) :: successful
        end function poll_agent_worker

        subroutine close_agent_worker(worker,cancelled) bind(C,name='studio_agent_close')
            import c_ptr,c_int
            implicit none(type,external)
            type(c_ptr),value :: worker
            integer(c_int),value :: cancelled
        end subroutine close_agent_worker

        integer(c_int) function c_append_agent_frame(path,data,length) bind(C,name='studio_append_event')
            import c_char,c_int,c_size_t,c_ptr
            implicit none(type,external)
            type(c_ptr),value :: path
            integer(c_size_t),value :: length
            character(kind=c_char),intent(in) :: data(length)
        end function c_append_agent_frame

        integer(c_int) function seek_agent_file(descriptor,offset) bind(C,name='studio_agent_seek')
            import c_int,c_int64_t
            implicit none(type,external)
            integer(c_int),value :: descriptor
            integer(c_int64_t),value :: offset
        end function seek_agent_file

        integer(c_int64_t) function epoch_microseconds() bind(C,name='studio_epoch_microseconds')
            import c_int64_t
            implicit none(type,external)
        end function epoch_microseconds

        integer(c_int) function c_set_process_environment(name,value) bind(C,name='studio_set_environment')
            import c_int,c_ptr
            implicit none(type,external)
            type(c_ptr),value :: name,value
        end function c_set_process_environment

        integer(c_int) function c_unset_process_environment(name) bind(C,name='studio_unset_environment')
            import c_int,c_ptr
            implicit none(type,external)
            type(c_ptr),value :: name
        end function c_unset_process_environment
    end interface

contains

    type(c_ptr) function start_agent_worker(program,directory) result(value)
        character(kind=c_char,len=*),intent(in) :: program,directory
        character(kind=c_char,len=len(program)+1),target :: c_program
        character(kind=c_char,len=len(directory)+1),target :: c_directory

        c_program=program//c_null_char
        c_directory=directory//c_null_char
        value=c_start_agent_worker(c_loc(c_program(1:1)),c_loc(c_directory(1:1)))
    end function start_agent_worker

    integer(c_int) function append_agent_frame(path,data,length) result(value)
        character(kind=c_char,len=*),intent(in) :: path
        integer(c_size_t),intent(in) :: length
        character(kind=c_char),intent(in) :: data(length)
        character(kind=c_char,len=len(path)+1),target :: c_path

        c_path=path//c_null_char
        value=c_append_agent_frame(c_loc(c_path(1:1)),data,length)
    end function append_agent_frame

    integer(c_int) function set_process_environment(name,value) result(status)
        character(kind=c_char,len=*),intent(in) :: name,value
        character(kind=c_char,len=len(name)+1),target :: c_name
        character(kind=c_char,len=len(value)+1),target :: c_value

        c_name=name//c_null_char
        c_value=value//c_null_char
        status=c_set_process_environment(c_loc(c_name(1:1)),c_loc(c_value(1:1)))
    end function set_process_environment

    integer(c_int) function unset_process_environment(name) result(value)
        character(kind=c_char,len=*),intent(in) :: name
        character(kind=c_char,len=len(name)+1),target :: c_name

        c_name=name//c_null_char
        value=c_unset_process_environment(c_loc(c_name(1:1)))
    end function unset_process_environment

end module forcad_studio_ai_system
