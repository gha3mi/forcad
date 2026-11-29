module studio_assistant_system
    use, intrinsic :: iso_c_binding, only: c_char,c_int,c_int64_t,c_ptr,c_size_t,c_loc
    use studio_platform_files, only: assistant_platform=>studio_platform,platform_macos,platform_windows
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
        character(kind=c_char,len=*),target,intent(in) :: program,directory

        value=c_start_agent_worker(c_loc(program(1:1)),c_loc(directory(1:1)))
    end function start_agent_worker

    integer(c_int) function append_agent_frame(path,data,length) result(value)
        character(kind=c_char,len=*),target,intent(in) :: path
        integer(c_size_t),intent(in) :: length
        character(kind=c_char),intent(in) :: data(length)

        value=c_append_agent_frame(c_loc(path(1:1)),data,length)
    end function append_agent_frame

    integer(c_int) function set_process_environment(name,value) result(status)
        character(kind=c_char,len=*),target,intent(in) :: name,value

        status=c_set_process_environment(c_loc(name(1:1)),c_loc(value(1:1)))
    end function set_process_environment

    integer(c_int) function unset_process_environment(name) result(value)
        character(kind=c_char,len=*),target,intent(in) :: name

        value=c_unset_process_environment(c_loc(name(1:1)))
    end function unset_process_environment

end module studio_assistant_system
