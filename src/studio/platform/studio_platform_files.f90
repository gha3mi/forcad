module studio_platform_files
    use, intrinsic :: iso_c_binding, only: c_char,c_int,c_int64_t,c_size_t,c_ptr,c_null_char,c_associated,c_f_pointer,c_loc
    implicit none(type, external)
    private

    integer(c_int), parameter, public :: current_directory=-100_c_int
    integer(c_int), parameter, public :: platform_macos=1,platform_windows=2
    public :: studio_platform
    integer(c_int), parameter :: regular_file=1_c_int

    type,bind(C),public :: file_metadata
        integer(c_int) :: kind,owned,is_private,links
        integer(c_int64_t) :: volume,inode,bytes
    end type file_metadata

    public :: open_directory,open_regular,create_private_file,create_private_directory,private_directory,restrict_file
    public :: close_file,inspect_path,inspect_file,inspect_entry,is_regular_file,same_file
    public :: read_file,write_file,rename_child,remove_child,replace_file,resolved_file_path
    public :: temporary_private_directory,make_private_child,create_private_child,copy_open_file,publish_file,last_path_separator
    public :: reserve_private_file

    interface
        integer(c_int) function studio_platform() bind(C,name='studio_assistant_platform')
            import c_int
            implicit none(type,external)
        end function studio_platform

        integer(c_int) function c_open_directory(parent,path) bind(C,name='studio_open_directory')
            import c_int,c_ptr
            implicit none(type, external)
            integer(c_int),value :: parent
            type(c_ptr),value :: path
        end function c_open_directory

        integer(c_int) function c_open_regular(parent,path) bind(C,name='studio_open_regular')
            import c_int,c_ptr
            implicit none(type, external)
            integer(c_int),value :: parent
            type(c_ptr),value :: path
        end function c_open_regular

        integer(c_int) function c_create_private_file(parent,path) bind(C,name='studio_create_file')
            import c_int,c_ptr
            implicit none(type, external)
            integer(c_int),value :: parent
            type(c_ptr),value :: path
        end function c_create_private_file

        integer(c_int) function c_mkdir_private(parent,path) bind(C,name='studio_mkdir_private')
            import c_int,c_ptr
            implicit none(type, external)
            integer(c_int),value :: parent
            type(c_ptr),value :: path
        end function c_mkdir_private

        integer(c_int) function c_restrict_file(path) bind(C,name='studio_restrict_file')
            import c_int,c_ptr
            implicit none(type,external)
            type(c_ptr),value :: path
        end function c_restrict_file

        integer(c_int) function c_is_private_directory(path) bind(C,name='studio_is_private_directory')
            import c_int,c_ptr
            implicit none(type, external)
            type(c_ptr),value :: path
        end function c_is_private_directory

        integer(c_int) function close_file(descriptor) bind(C,name='studio_close_fd')
            import c_int
            implicit none(type, external)
            integer(c_int),value :: descriptor
        end function close_file

        integer(c_int) function inspect_file(descriptor,metadata) bind(C,name='studio_inspect_fd')
            import c_int,file_metadata
            implicit none(type, external)
            integer(c_int),value :: descriptor
            type(file_metadata),intent(out) :: metadata
        end function inspect_file

        integer(c_int) function c_inspect_entry(parent,path,metadata) bind(C,name='studio_inspect_entry')
            import c_int,file_metadata,c_ptr
            implicit none(type, external)
            integer(c_int),value :: parent
            type(c_ptr),value :: path
            type(file_metadata),intent(out) :: metadata
        end function c_inspect_entry

        integer(c_int64_t) function read_file(descriptor,buffer,bytes) bind(C,name='studio_read_fd')
            import c_int,c_int64_t,c_size_t,c_char
            implicit none(type, external)
            integer(c_int),value :: descriptor
            integer(c_size_t),value :: bytes
            character(kind=c_char),intent(inout) :: buffer(bytes)
        end function read_file

        integer(c_int64_t) function write_file(descriptor,buffer,bytes) bind(C,name='studio_write_fd')
            import c_int,c_int64_t,c_size_t,c_char
            implicit none(type, external)
            integer(c_int),value :: descriptor
            integer(c_size_t),value :: bytes
            character(kind=c_char),intent(in) :: buffer(bytes)
        end function write_file

        integer(c_int) function c_rename_child(parent,old_name,target,new_name,replace) bind(C,name='studio_rename_child')
            import c_int,c_ptr
            implicit none(type, external)
            integer(c_int),value :: parent,target,replace
            type(c_ptr),value :: old_name,new_name
        end function c_rename_child

        integer(c_int) function c_remove_child(parent,path,directory) bind(C,name='studio_remove_child')
            import c_int,c_ptr
            implicit none(type, external)
            integer(c_int),value :: parent,directory
            type(c_ptr),value :: path
        end function c_remove_child

        integer(c_int) function c_replace_file(old_path,new_path) bind(C,name='studio_replace_path')
            import c_int,c_ptr
            implicit none(type, external)
            type(c_ptr),value :: old_path,new_path
        end function c_replace_file

        type(c_ptr) function c_native_realpath(path) bind(C,name='studio_realpath')
            import c_ptr
            implicit none(type, external)
            type(c_ptr),value :: path
        end function c_native_realpath

        integer(c_size_t) function string_length(address) bind(C,name='strlen')
            import c_ptr,c_size_t
            implicit none(type, external)
            type(c_ptr),value :: address
        end function string_length

        subroutine release(address) bind(C,name='free')
            import c_ptr
            implicit none(type, external)
            type(c_ptr),value :: address
        end subroutine release

        pure integer(c_size_t) function find_separator(path,length) bind(C,name='studio_path_separator')
            import c_char,c_size_t
            implicit none(type,external)
            integer(c_size_t),value :: length
            character(kind=c_char),intent(in) :: path(length)
        end function find_separator

        integer(c_int) function fill_suffix(name,length) bind(C,name='studio_fill_suffix')
            import c_char,c_int,c_size_t
            implicit none(type, external)
            integer(c_size_t),value :: length
            character(kind=c_char),intent(out) :: name(length)
        end function fill_suffix

        integer(c_int) function c_copy_open_file(descriptor,path) bind(C,name='studio_copy_from_fd')
            import c_int,c_ptr
            implicit none(type, external)
            integer(c_int),value :: descriptor
            type(c_ptr),value :: path
        end function c_copy_open_file

        integer(c_int) function c_publish_file(path,parent,leaf,replace) bind(C,name='studio_publish_file')
            import c_int,c_ptr
            implicit none(type, external)
            type(c_ptr),value :: path,leaf
            integer(c_int),value :: parent,replace
        end function c_publish_file
    end interface

contains

    integer(c_int) function open_directory(parent,path) result(value)
        integer(c_int),intent(in) :: parent
        character(kind=c_char,len=*),intent(in) :: path
        character(kind=c_char,len=len(path)+1),target :: c_path

        c_path=path//c_null_char
        value=c_open_directory(parent,c_loc(c_path(1:1)))
    end function open_directory

    integer(c_int) function open_regular(parent,path) result(value)
        integer(c_int),intent(in) :: parent
        character(kind=c_char,len=*),intent(in) :: path
        character(kind=c_char,len=len(path)+1),target :: c_path

        c_path=path//c_null_char
        value=c_open_regular(parent,c_loc(c_path(1:1)))
    end function open_regular

    integer(c_int) function create_private_file(parent,path) result(value)
        integer(c_int),intent(in) :: parent
        character(kind=c_char,len=*),intent(in) :: path
        character(kind=c_char,len=len(path)+1),target :: c_path

        c_path=path//c_null_char
        value=c_create_private_file(parent,c_loc(c_path(1:1)))
    end function create_private_file

    integer(c_int) function mkdir_private(parent,path) result(value)
        integer(c_int),intent(in) :: parent
        character(kind=c_char,len=*),intent(in) :: path
        character(kind=c_char,len=len(path)+1),target :: c_path

        c_path=path//c_null_char
        value=c_mkdir_private(parent,c_loc(c_path(1:1)))
    end function mkdir_private

    integer(c_int) function restrict_file(path) result(value)
        character(kind=c_char,len=*),intent(in) :: path
        character(kind=c_char,len=len(path)+1),target :: c_path

        c_path=path//c_null_char
        value=c_restrict_file(c_loc(c_path(1:1)))
    end function restrict_file

    integer(c_int) function is_private_directory(path) result(value)
        character(kind=c_char,len=*),intent(in) :: path
        character(kind=c_char,len=len(path)+1),target :: c_path

        c_path=path//c_null_char
        value=c_is_private_directory(c_loc(c_path(1:1)))
    end function is_private_directory

    integer(c_int) function inspect_entry(parent,path,metadata) result(value)
        integer(c_int),intent(in) :: parent
        character(kind=c_char,len=*),intent(in) :: path
        type(file_metadata),intent(out) :: metadata
        character(kind=c_char,len=len(path)+1),target :: c_path

        c_path=path//c_null_char
        value=c_inspect_entry(parent,c_loc(c_path(1:1)),metadata)
    end function inspect_entry

    integer(c_int) function rename_child(parent,old_name,target,new_name,replace) result(value)
        integer(c_int),intent(in) :: parent,target,replace
        character(kind=c_char,len=*),intent(in) :: old_name,new_name
        character(kind=c_char,len=len(old_name)+1),target :: c_old_name
        character(kind=c_char,len=len(new_name)+1),target :: c_new_name

        c_old_name=old_name//c_null_char
        c_new_name=new_name//c_null_char
        value=c_rename_child(parent,c_loc(c_old_name(1:1)),target,c_loc(c_new_name(1:1)),replace)
    end function rename_child

    integer(c_int) function remove_child(parent,path,directory) result(value)
        integer(c_int),intent(in) :: parent,directory
        character(kind=c_char,len=*),intent(in) :: path
        character(kind=c_char,len=len(path)+1),target :: c_path

        c_path=path//c_null_char
        value=c_remove_child(parent,c_loc(c_path(1:1)),directory)
    end function remove_child

    integer(c_int) function replace_file(old_path,new_path) result(value)
        character(kind=c_char,len=*),intent(in) :: old_path,new_path
        character(kind=c_char,len=len(old_path)+1),target :: c_old_path
        character(kind=c_char,len=len(new_path)+1),target :: c_new_path

        c_old_path=old_path//c_null_char
        c_new_path=new_path//c_null_char
        value=c_replace_file(c_loc(c_old_path(1:1)),c_loc(c_new_path(1:1)))
    end function replace_file

    type(c_ptr) function native_realpath(path) result(value)
        character(kind=c_char,len=*),intent(in) :: path
        character(kind=c_char,len=len(path)+1),target :: c_path

        c_path=path//c_null_char
        value=c_native_realpath(c_loc(c_path(1:1)))
    end function native_realpath

    integer(c_int) function copy_open_file(descriptor,path) result(value)
        integer(c_int),intent(in) :: descriptor
        character(kind=c_char,len=*),intent(in) :: path
        character(kind=c_char,len=len(path)+1),target :: c_path

        c_path=path//c_null_char
        value=c_copy_open_file(descriptor,c_loc(c_path(1:1)))
    end function copy_open_file

    integer(c_int) function publish_file(path,parent,leaf,replace) result(value)
        character(kind=c_char,len=*),intent(in) :: path,leaf
        integer(c_int),intent(in) :: parent,replace
        character(kind=c_char,len=len(path)+1),target :: c_path
        character(kind=c_char,len=len(leaf)+1),target :: c_leaf

        c_path=path//c_null_char
        c_leaf=leaf//c_null_char
        value=c_publish_file(c_loc(c_path(1:1)),parent,c_loc(c_leaf(1:1)),replace)
    end function publish_file

    pure integer function last_path_separator(path) result(position)
        character(*),intent(in) :: path

        position=int(find_separator(path,len(path,kind=c_size_t)))
    end function last_path_separator

    logical function inspect_path(path,metadata) result(found)
        character(*),intent(in) :: path
        type(file_metadata),intent(out) :: metadata

        found=inspect_entry(current_directory,path,metadata)==0
    end function inspect_path

    pure logical function is_regular_file(metadata) result(regular)
        type(file_metadata),intent(in) :: metadata

        regular=metadata%kind==regular_file
    end function is_regular_file

    pure logical function same_file(first,second) result(matches)
        type(file_metadata),intent(in) :: first,second

        matches=first%kind==second%kind.and.first%volume==second%volume.and.first%inode==second%inode
    end function same_file

    function resolved_file_path(path) result(resolved)
        character(*),intent(in) :: path
        character(:),allocatable :: resolved
        character(kind=c_char),pointer :: bytes(:)
        type(c_ptr) :: address
        integer :: i,n

        resolved=''
        if(len_trim(path)==0.or.index(path,c_null_char)>0)return
        address=native_realpath(trim(path))
        if(.not.c_associated(address))return
        n=int(string_length(address))
        call c_f_pointer(address,bytes,[n])
        resolved=repeat(' ',n)
        do i=1,n
            resolved(i:i)=bytes(i)
        end do
        call release(address)
    end function resolved_file_path

    logical function private_directory(path) result(valid)
        character(*),intent(in) :: path

        valid=is_private_directory(path)==1_c_int
    end function private_directory

    logical function create_private_directory(path) result(created)
        character(*),intent(in) :: path

        created=mkdir_private(current_directory,path)==0
    end function create_private_directory

    logical function create_private_child(parent,name) result(created)
        integer(c_int),intent(in) :: parent
        character(*),intent(in) :: name

        created=mkdir_private(parent,name)==0
    end function create_private_child

    function make_private_child(parent,prefix) result(name)
        integer(c_int),intent(in) :: parent
        character(*),intent(in) :: prefix
        character(:),allocatable :: name
        character(kind=c_char,len=16) :: suffix
        type(file_metadata) :: existing
        integer :: attempt

        name=''
        do attempt=1,8
            if(fill_suffix(suffix,len(suffix,kind=c_size_t))/=0)return
            if(mkdir_private(parent,prefix//suffix)==0)then
                name=prefix//suffix
                return
            end if
            if(inspect_entry(parent,prefix//suffix,existing)/=0)return
        end do
    end function make_private_child

    function reserve_private_file(parent,prefix,extension) result(path)
        character(*),intent(in) :: parent,prefix,extension
        character(:),allocatable :: path,leaf
        character(kind=c_char,len=16) :: suffix
        integer(c_int) :: directory,file,closed
        integer :: i

        path=''
        if(len(parent)==0)return
        directory=open_directory(current_directory,parent)
        if(directory<0)return
        do i=1,8
            if(fill_suffix(suffix,len(suffix,kind=c_size_t))/=0)exit
            leaf=prefix//suffix//extension
            file=create_private_file(directory,leaf)
            if(file<0)cycle
            closed=close_file(file)
            if(closed==0)path=parent//'/'//leaf
            if(closed/=0)closed=remove_child(directory,leaf,0_c_int)
            exit
        end do
        closed=close_file(directory)
    end function reserve_private_file

    function temporary_private_directory(parent,prefix) result(path)
        character(*),intent(in) :: parent,prefix
        character(:),allocatable :: path,root,leaf
        integer(c_int) :: descriptor,status

        path=''
        root=resolved_file_path(parent)
        if(len(root)==0)return
        descriptor=open_directory(current_directory,root)
        if(descriptor<0)return
        leaf=make_private_child(descriptor,prefix)
        status=close_file(descriptor)
        if(len(leaf)==0)return
        if(root(len(root):)=='/')then
            path=root//leaf
        else
            path=root//'/'//leaf
        end if
    end function temporary_private_directory
end module studio_platform_files
