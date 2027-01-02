module forcad_studio_mcp_paths
    use, intrinsic :: iso_c_binding, only: c_int
    use forcad_studio_state, only: studio_t
    use forcad_studio_exchange, only: studio_exchange_suffix
    use forcad_studio_platform_files, only: file_metadata,current_directory,open_directory,close_file, &
        is_regular_file,inspect_entry,inspect_file,same_file
    implicit none(type, external)
    private
    public :: valid_file_path,open_project_parent,project_prefix,checked_export_path,export_extension

    integer,parameter :: maximum_path=1024
contains

    logical function export_extension(suffix) result(allowed)
        character(*),intent(in) :: suffix

        allowed=any(suffix==[character(5)::'.igs','.iges','.vtk','.fcad','.f90','.png'])
    end function export_extension

    function checked_export_path(s,path) result(absolute)
        type(studio_t),intent(in) :: s
        character(*),intent(in) :: path
        character(:),allocatable :: absolute,suffix,leaf,error
        type(file_metadata) :: metadata
        integer(c_int) :: parent,status,ignored

        absolute=''
        if(.not.valid_file_path(path))return
        suffix=studio_exchange_suffix(path)
        if(.not.export_extension(suffix))return
        if(suffix=='.png')then
            call open_project_parent(s,path,parent,leaf,error,managed_area='screenshots')
        else
            call open_project_parent(s,path,parent,leaf,error)
        end if
        if(len(error)>0)return
        status=inspect_entry(parent,leaf,metadata)
        ignored=close_file(parent)
        if(status/=0)return
        if(.not.is_regular_file(metadata).or.metadata%links/=1)return
        absolute=project_prefix(s%document%project_directory)//path
    end function checked_export_path

    function project_prefix(folder) result(prefix)
        character(*),intent(in) :: folder
        character(:),allocatable :: prefix
        integer :: last

        last=len_trim(folder)
        do while(last>0)
            if(folder(last:last)/='/')exit
            last=last-1
        end do
        prefix=folder(:last)//'/'
    end function project_prefix

    logical function valid_file_path(path) result(valid)
        character(*),intent(in) :: path
        integer :: i,code

        valid=.false.
        if(len(path)<1.or.len(path)>maximum_path.or.len_trim(path)/=len(path))return
        if(path(1:1)=='/'.or.path(len(path):)=='/'.or.scan(path,achar(92)//':')>0)return
        do i=1,len(path)
            code=iachar(path(i:i))
            if(code<32.or.code==127)return
        end do
        valid=.true.
    end function valid_file_path

    subroutine open_project_parent(s,path,parent,leaf,error,managed_area)
        type(studio_t),intent(in) :: s
        character(*),intent(in) :: path
        character(*),intent(in),optional :: managed_area
        integer(c_int),intent(out) :: parent
        character(:),allocatable,intent(out) :: leaf,error
        character(:),allocatable :: component
        integer(c_int) :: child,ignored
        integer :: first,next

        leaf=''
        parent=-1
        error='Assign a project folder before importing or exporting files.'
        if(.not.allocated(s%document%project_directory))return
        if(len_trim(s%document%project_directory)==0)return
        parent=open_directory(current_directory,trim(s%document%project_directory))
        if(parent<0)return

        error='Choose an existing directory inside the project folder and use a path without links or traversal.'
        first=1
        do
            next=index(path(first:),'/')
            if(next==0)then
                leaf=path(first:)
                if(len(leaf)>0.and.leaf/='.'.and.leaf/='..')then
                    error=''
                    return
                end if
                exit
            end if
            component=path(first:first+next-2)
            if(len(component)==0.or.component=='.'.or.component=='..')exit
            child=open_directory(parent,component)
            if(child<0)exit
            if(private_exchange_directory(parent,child))then
                if(.not.allowed_managed_area(path,first,managed_area))then
                    ignored=close_file(child)
                    error='Choose a location outside ForCAD Studio’s private storage.'
                    exit
                end if
            end if
            ignored=close_file(parent)
            parent=child
            first=first+next
        end do
        ignored=close_file(parent)
        parent=-1
    end subroutine open_project_parent

    logical function private_exchange_directory(parent,child) result(private)
        integer(c_int),intent(in) :: parent,child
        type(file_metadata) :: directory,entry

        private=.true.
        if(inspect_file(child,directory)/=0)return
        if(inspect_entry(parent,'.forcad',entry)==0)then
            if(same_file(directory,entry))return
        end if
        if(inspect_entry(parent,'.forcad-studio',entry)==0)then
            if(same_file(directory,entry))return
        end if
        private=.false.
    end function private_exchange_directory

    logical function allowed_managed_area(path,first,area) result(allowed)
        character(*),intent(in) :: path
        integer,intent(in) :: first
        character(*),intent(in),optional :: area

        allowed=.false.
        if(first/=1.or..not.present(area))return
        allowed=index(path,'.forcad/'//area//'/')==1
    end function allowed_managed_area

end module forcad_studio_mcp_paths
