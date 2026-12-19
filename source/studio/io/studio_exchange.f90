! Connect file exchange to ForCAD and its IGES dependency. The dependency's
! reader runs in a child process because malformed input can terminate it.
module studio_exchange
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
    use, intrinsic :: iso_c_binding, only: c_double
    use, intrinsic :: iso_fortran_env, only: int64
    use studio_single_patch, only: studio_patch_catalog,publish_native_patches,copy_single_patch_geometry
    use studio_mesh, only: studio_mesh_t
    use fordebug, only: debug,debug_error
    use studio_forcad, only: rk,studio_native_patch,native_patch_kind,affine_transform_t,transform_patch, &
        decode_studio_iges=>write_iges_worker_output, read_iges_worker_output, &
        write_native_iges, write_iges_units, write_native_vtk, write_native_multipatch_vtk, write_mesh_vtk, native_multipatch_vtk_path_limit
    use qt, only: QCoreApplication_applicationFilePath, QProcess, QProcess_NormalExit, &
        QProcess_NotRunning, QProcess_nullDevice, QTemporaryDir
    use studio_project_file, only: read_patch,write_patch
    use studio_platform_files, only: replace_file,last_path_separator,file_metadata,inspect_path,is_regular_file
    use studio_units, only: unitless,unit_m,valid_unit_id,display_length
    use studio_storage_paths, only: studio_work_directory
    use studio_presentation_text, only: entity_name,integer_text
    implicit none(type, external)
    private
    public :: import_studio_iges,export_studio_patch,export_studio_multipatch,dispatch_studio_iges_worker
    public :: studio_exchange_suffix,export_studio_mesh,missing_export_selection

    character(*), parameter :: decode_switch='--decode-iges',encode_switch='--encode-iges'
    character(*), parameter :: patch_payload='patch.bin',raw_iges_file='geometry.igs'
    character(*), parameter :: staged_iges_source='source.igs',decoded_patches='geometry'
    integer, parameter :: name_length=32

contains
    subroutine exchange_error(code,location,message,suggestion,error,diagnostic)
        integer,intent(in) :: code
        character(*),intent(in) :: location,message,suggestion
        character(:),allocatable,intent(out) :: error
        type(debug),optional,intent(out) :: diagnostic

        error=message
        if(present(diagnostic))call diagnostic%set(code=code,category='workspace',location=location,message=error, &
            suggestion=suggestion,severity=debug_error)
    end subroutine

    subroutine missing_export_selection(error,diagnostic)
        character(:),allocatable,intent(out) :: error
        type(debug),optional,intent(out) :: diagnostic
        call exchange_error(2082,'export_geometry','The selected geometry is unavailable.', &
            'Select a patch or a valid multipatch to export.',error,diagnostic)
    end subroutine

    function studio_exchange_suffix(path) result(suffix)
        character(*),intent(in) :: path
        character(:),allocatable :: suffix
        integer :: i,dot,slash,code
        suffix=''
        dot=index(path,'.',back=.true.)
        slash=last_path_separator(path)
        if(dot<=slash+1)return
        suffix=path(dot:)
        do i=1,len(suffix)
            code=iachar(suffix(i:i))
            if(code>=iachar('A').and.code<=iachar('Z'))suffix(i:i)=achar(code+32)
        end do
    end function studio_exchange_suffix

    subroutine import_studio_iges(path,kind,variant,count,skipped,error,catalog,model_unit,source_unit,needs_source_unit,project_directory,diagnostic)
        type(debug),optional,intent(out) :: diagnostic
        type(debug) :: issue
        character(*),intent(in) :: path
        character(*),intent(in),optional :: project_directory
        integer,intent(out) :: kind,variant,count,skipped
        character(:),allocatable,intent(out) :: error
        type(studio_patch_catalog),intent(inout),optional :: catalog
        integer,intent(in),optional :: model_unit,source_unit
        logical,intent(out),optional :: needs_source_unit
        type(studio_native_patch),allocatable :: geometries(:)
        character(name_length),allocatable :: names(:)
        character(:),allocatable :: directory,source,decoded
        type(QTemporaryDir) :: workspace
        integer :: destination_unit,i
        real(rk) :: file_unit_metres,file_scale

        kind=0; variant=0; count=0; skipped=0
        if(present(needs_source_unit))needs_source_unit=.false.
        destination_unit=unitless
        if(present(model_unit))destination_unit=model_unit
        directory=studio_work_directory(project_directory)
        if(len(directory)==0)then
            call exchange_error(2072,'import_iges','Could not prepare a private workspace for IGES import.', &
                'Select a writable project folder with space for temporary files.',error,diagnostic)
            return
        end if
        workspace=QTemporaryDir(directory//'/iges-import.XXXXXX')
        if(.not.workspace%isValid())then
            call workspace%delete()
            call exchange_error(2072,'import_iges','Could not prepare a private workspace for IGES import.', &
                'Select a writable project folder with space for temporary files.',error,diagnostic)
            return
        end if
        directory=workspace%path()
        source=workspace%filePath(staged_iges_source)
        decoded=workspace%filePath(decoded_patches)
        if(.not.copy_source(path,source))then
            call exchange_error(2073,'import_iges','Could not read the IGES source file.', &
                'Choose a readable, nonempty IGES file.',error,diagnostic)
        else if(.not.run_iges_worker([character(len(decode_switch))::decode_switch,staged_iges_source,decoded_patches],directory,issue))then
            if(issue%ok)then
                call exchange_error(2074,'import_iges','The IGES reader could not decode this file.', &
                    'Check the file format and try exporting the source geometry again.',error,diagnostic)
            else
                if(present(diagnostic))diagnostic=issue
                error=trim(issue%get_message())
            end if
        else
            call read_iges_worker_output(decoded,geometries,skipped,error,file_unit_metres,file_scale,issue)
            if(len(error)==0)call convert_iges_units(geometries,destination_unit,file_unit_metres,file_scale,source_unit,needs_source_unit,error,issue)
            if(present(diagnostic))diagnostic=issue
            if(len(error)==0)then
                allocate(names(size(geometries)))
                do i=1,size(geometries)
                    names(i)='Imported '//entity_name(native_patch_kind(geometries(i)%geometry))//' '//integer_text(i)
                end do
                call publish_native_patches(geometries,names,kind,variant,error,catalog=catalog)
                if(len(error)==0)then
                    count=size(geometries)
                else if(present(diagnostic))then
                    call diagnostic%set(code=2075,category='workspace',location='import_iges',message=error, &
                        suggestion='Check the active project and the geometry in the source file.',severity=debug_error)
                end if
            end if
        end if
        call workspace%delete()
    end subroutine import_studio_iges

    subroutine convert_iges_units(geometries,model_unit,file_unit_metres,file_scale,source_unit,needs_source_unit,error,diagnostic)
        type(debug), intent(out) :: diagnostic
        type(studio_native_patch), intent(inout) :: geometries(:)
        integer, intent(in) :: model_unit
        real(rk), intent(in) :: file_unit_metres,file_scale
        integer, intent(in), optional :: source_unit
        logical, intent(out), optional :: needs_source_unit
        character(:), allocatable, intent(out) :: error
        type(affine_transform_t) :: transform
        real(rk) :: metres,factor
        real(c_double) :: conversion
        integer :: i

        error=''
        if(present(needs_source_unit))needs_source_unit=.false.
        if(model_unit==unitless)return
        if(.not.valid_unit_id(model_unit))then
            call exchange_error(2076,'import_iges','The project model unit is unavailable.', &
                'Set the project units before importing the file.',error,diagnostic)
            return
        end if
        if(.not.ieee_is_finite(file_scale).or.file_scale<=0.0_rk)then
            call exchange_error(2077,'import_iges','The IGES file contains an invalid model-space scale.', &
                'Export the source file with a positive, finite model-space scale.',error,diagnostic)
            return
        end if

        metres=file_unit_metres
        if(metres==0.0_rk)then
            if(present(source_unit))then
                if(source_unit==unitless)return
                if(valid_unit_id(source_unit))metres=real(display_length(1.0_c_double,source_unit,unit_m),rk)
            end if
            if(metres==0.0_rk)then
                if(present(needs_source_unit))needs_source_unit=.true.
                call exchange_error(2078,'import_iges','The IGES file does not identify its length units.', &
                    'Choose a source unit or keep the original coordinates.',error,diagnostic)
                return
            end if
        end if

        if(.not.convert_scale())then
            call exchange_error(2079,'import_iges','The IGES length conversion exceeds the supported coordinate range.', &
                'Check the source units and model-space scale.',error,diagnostic)
            return
        end if
        if(conversion==1.0_c_double)return
        transform%linear=conversion*transform%linear
        do i=1,size(geometries)
            if(.not.transform_patch(geometries(i)%geometry,transform,diagnostic))then
                error=trim(diagnostic%get_message())
                return
            end if
        end do
    contains
        logical function convert_scale() result(valid)
            valid=.false.
            factor=metres*real(display_length(1.0_c_double,unit_m,model_unit),rk)
            if(file_scale<1.0_rk)then
                if(factor>huge(factor)*file_scale)return
            end if
            factor=factor/file_scale
            if(factor<=0.0_rk.or.exponent(factor)>maxexponent(conversion))return
            if(exponent(factor)==maxexponent(conversion))then
                if(fraction(factor)>real(fraction(huge(conversion)),rk))return
            end if
            conversion=real(factor,c_double)
            valid=ieee_is_finite(conversion).and.conversion>0.0_c_double
        end function
    end subroutine convert_iges_units

    logical function copy_source(path,destination) result(copied)
        character(*),intent(in) :: path,destination
        character(65536) :: block
        integer :: input,output,status,n
        integer(int64) :: total,remaining
        copied=.false.
        inquire(file=path,size=total,iostat=status)
        if(status/=0.or.total<=0)return
        open(newunit=input,file=path,status='old',access='stream',form='unformatted',action='read',iostat=status)
        if(status/=0)return
        open(newunit=output,file=destination,status='new',access='stream',form='unformatted',action='write',iostat=status)
        if(status/=0)then
            close(input)
            return
        end if
        remaining=total
        do while(remaining>0)
            n=int(min(remaining,int(len(block),int64)))
            read(input,iostat=status)block(:n)
            if(status/=0)exit
            write(output,iostat=status)block(:n)
            if(status/=0)exit
            remaining=remaining-n
        end do
        close(input)
        close(output,iostat=status)
        copied=remaining==0.and.status==0
    end function copy_source

    logical function run_iges_worker(arguments,working_directory,issue) result(succeeded)
        type(debug),intent(out) :: issue
        character(*),intent(in) :: arguments(:)
        character(*),intent(in) :: working_directory
        character(:),allocatable :: executable
        type(QProcess) :: worker
        logical :: finished

        succeeded=.false.
        executable=QCoreApplication_applicationFilePath()
        if(len(executable)==0)return

        worker=QProcess()
        call worker%setWorkingDirectory(working_directory)
        call worker%setStandardOutputFile(QProcess_nullDevice())
        call worker%setStandardErrorFile(QProcess_nullDevice())
        call worker%start(executable,arguments)
        if(worker%waitForStarted())then
            finished=worker%waitForFinished(-1)
            if(finished.or.worker%state()==QProcess_NotRunning)then
                if(worker%exitStatus()==QProcess_NormalExit)then
                    succeeded=worker%exitCode()==0
                    if(worker%exitCode()==2)then
                        if(arguments(1)==decode_switch)then
                            call read_worker_report(working_directory//'/'//decoded_patches,issue)
                        else
                            call read_worker_report(working_directory//'/'//raw_iges_file,issue)
                        end if
                    end if
                end if
            end if
        end if
        call worker%delete()
    end function run_iges_worker

    ! A failed worker can return the six public fields in its existing private output stream.
    subroutine read_worker_report(output,issue)
        character(*),intent(in) :: output
        type(debug),intent(out) :: issue
        character(:),allocatable :: category,location,message,suggestion
        integer :: unit,io,code,severity

        ! Use the exact field widths of the writer without requiring a constant
        ! expression involving type-bound procedures in a declaration.
        category=issue%get_category()
        location=issue%get_location()
        message=issue%get_message()
        suggestion=issue%get_suggestion()
        open(newunit=unit,file=output,status='old',access='stream',form='unformatted',action='read',iostat=io)
        if(io/=0)return
        read(unit,iostat=io)code,severity,category,location,message,suggestion
        close(unit)
        if(io==0)call issue%set(code=code,severity=severity,category=category,location=location,message=message,suggestion=suggestion)
    end subroutine

    subroutine dispatch_studio_iges_worker()
        type(debug) :: issue
        integer :: unit,io
        character(len=len(decode_switch)) :: mode
        character(:),allocatable :: source,destination
        integer :: length,status

        call get_command_argument(1,mode,status=status)
        if(status/=0)return
        select case(mode)
        case(decode_switch)
            if(command_argument_count()/=3)stop 1,quiet=.true.
            call get_command_argument(2,length=length,status=status)
            if(status/=0)stop 1,quiet=.true.
            allocate(character(length)::source)
            call get_command_argument(2,source(:),status=status)
            if(status/=0)stop 1,quiet=.true.
            call get_command_argument(3,length=length,status=status)
            if(status/=0)stop 1,quiet=.true.
            allocate(character(length)::destination)
            call get_command_argument(3,destination(:),status=status)
            if(status/=0)stop 1,quiet=.true.
            status=decode_studio_iges(source,destination,issue)
        case(encode_switch)
            if(command_argument_count()/=1)stop 1,quiet=.true.
            destination=raw_iges_file
            status=merge(0,1,encode_staged_iges(issue))
        case default
            return
        end select
        if(status/=0.and..not.issue%ok)then
            open(newunit=unit,file=destination,status='replace',access='stream',form='unformatted',action='write',iostat=io)
            if(io==0)then
                write(unit,iostat=io)issue%get_code(),issue%get_severity(),issue%get_category(),issue%get_location(), &
                    issue%get_message(),issue%get_suggestion()
                close(unit)
                if(io==0)status=2
            end if
        end if
        stop status,quiet=.true.
    end subroutine dispatch_studio_iges_worker

    logical function encode_staged_iges(issue) result(written)
        type(debug),intent(out) :: issue
        class(*),allocatable :: geometry
        integer :: input,kind,status

        written=.false.
        open(newunit=input,file=patch_payload,status='old',access='stream',form='unformatted',action='read',iostat=status)
        if(status/=0)return
        read(input,iostat=status)kind
        if(status==0)then
            if(kind==1.or.kind==2)call read_patch(input,kind,geometry,status)
        end if
        close(input)
        if(status/=0.or..not.allocated(geometry))return
        written=write_native_iges(geometry,raw_iges_file,issue)
    end function encode_staged_iges

    logical function export_iges_in_worker(kind,geometry,directory,issue) result(written)
        type(debug),intent(out) :: issue
        integer,intent(in) :: kind
        class(*),intent(in) :: geometry
        character(*),intent(in) :: directory
        integer :: output,status,closed

        written=.false.
        open(newunit=output,file=directory//'/'//patch_payload,status='new',access='stream',form='unformatted',action='write',iostat=status)
        if(status/=0)return
        write(output,iostat=status)kind
        if(status==0)call write_patch(output,kind,geometry,status)
        close(output,iostat=closed)
        if(status/=0.or.closed/=0)return
        written=run_iges_worker([encode_switch],directory,issue)
    end function export_iges_in_worker

    subroutine export_studio_patch(kind,variant,path,error,model_unit,catalog,diagnostic)
        type(debug),optional,intent(out) :: diagnostic
        type(debug) :: issue
        integer,intent(in) :: kind,variant
        character(*),intent(in) :: path
        character(:),allocatable,intent(out) :: error
        integer,intent(in),optional :: model_unit
        type(studio_patch_catalog),intent(in),optional :: catalog
        class(*),allocatable :: geometry
        character(:),allocatable :: directory,output,with_units,suffix
        integer :: export_unit
        type(QTemporaryDir) :: workspace
        logical :: valid

        suffix=studio_exchange_suffix(path)
        if(suffix/='.igs'.and.suffix/='.iges'.and.suffix/='.vtk')then
            call exchange_error(2080,'export_geometry','The patch export format is unsupported.', &
                'Choose a destination ending in .igs, .iges, or .vtk.',error,diagnostic)
            return
        end if
        if(kind==3.and.suffix/='.vtk')then
            call exchange_error(2081,'export_geometry','IGES export supports curves and surfaces.', &
                'Use VTK to export a volume patch.',error,diagnostic)
            return
        end if
        call copy_single_patch_geometry(kind,variant,geometry,catalog=catalog)
        if(.not.allocated(geometry))then
            call missing_export_selection(error,diagnostic)
            return
        end if
        call prepare_export(path,workspace,error,diagnostic)
        if(len(error)>0)return
        directory=workspace%path()
        output=directory//'/patch'//suffix
        if(suffix=='.vtk')then
            valid=write_native_vtk(geometry,output,generate=.true.,diagnostic=issue)
        else
            output=directory//'/'//raw_iges_file
            valid=export_iges_in_worker(kind,geometry,directory,issue)
        end if
        export_unit=unitless
        if(present(model_unit))export_unit=model_unit
        if(valid.and.suffix/='.vtk')then
            with_units=directory//'/patch-with-units'//suffix
            valid=write_iges_units(output,with_units,export_unit)
            output=with_units
            if(.not.valid)call issue%set(code=2083,category='workspace',location='export_geometry', &
                message='Could not write the project units into the IGES file.', &
                suggestion='Check the project units and available storage.',severity=debug_error)
        end if
        call finish_export(valid,output,path,workspace,error,issue,diagnostic)
    end subroutine export_studio_patch

    subroutine export_studio_multipatch(native,path,error,diagnostic)
        type(debug),optional,intent(out) :: diagnostic
        type(debug) :: issue
        class(*),intent(in) :: native
        character(*),intent(in) :: path
        character(:),allocatable,intent(out) :: error
        class(*),allocatable :: geometry
        character(:),allocatable :: directory,prefix
        type(QTemporaryDir) :: workspace
        logical :: valid

        if(studio_exchange_suffix(path)/='.vtk')then
            call vtk_required(error,diagnostic)
            return
        end if
        call prepare_export(path,workspace,error,diagnostic)
        if(len(error)>0)return
        directory=workspace%path()
        prefix=directory//'/group'
        valid=.false.
        if(len(prefix)+len('_Xg.vtk')<=native_multipatch_vtk_path_limit)then
            allocate(geometry,source=native)
            valid=write_native_multipatch_vtk(geometry,prefix,generate=.true.,diagnostic=issue)
        else
            call issue%set(code=2084,category='workspace',location='export_geometry', &
                message='The destination path is too long for multipatch export.', &
                suggestion='Choose a directory with a shorter path.',severity=debug_error)
        end if
        call finish_export(valid,prefix//'_Xg.vtk',path,workspace,error,issue,diagnostic)
    end subroutine export_studio_multipatch

    subroutine export_studio_mesh(mesh,path,error,diagnostic)
        type(debug),optional,intent(out) :: diagnostic
        type(debug) :: issue
        type(studio_mesh_t),intent(in) :: mesh
        character(*),intent(in) :: path
        character(:),allocatable,intent(out) :: error
        character(:),allocatable :: output
        type(QTemporaryDir) :: workspace
        logical :: valid

        if(.not.allocated(mesh%parts).or.mesh%elements==0)then
            call exchange_error(2085,'export_mesh','There is no mesh to export.', &
                'Generate a mesh before exporting it.',error,diagnostic)
            return
        end if
        if(studio_exchange_suffix(path)/='.vtk')then
            call vtk_required(error,diagnostic)
            return
        end if
        call prepare_export(path,workspace,error,diagnostic)
        if(len(error)>0)return
        output=workspace%filePath('mesh.vtk')
        valid=write_mesh_vtk(output,mesh%kind,mesh%parts,mesh%connected_points,mesh%connected_cells,issue)
        call finish_export(valid,output,path,workspace,error,issue,diagnostic)
    end subroutine export_studio_mesh

    subroutine vtk_required(error,diagnostic)
        character(:),allocatable,intent(out) :: error
        type(debug),optional,intent(out) :: diagnostic

        call exchange_error(2086,'export_geometry','Multipatches and meshes require VTK export.', &
            'Choose a destination ending in .vtk.',error,diagnostic)
    end subroutine

    subroutine prepare_export(path,workspace,error,diagnostic)
        type(debug),optional,intent(out) :: diagnostic
        character(*),intent(in) :: path
        type(QTemporaryDir),intent(out) :: workspace
        character(:),allocatable,intent(out) :: error
        integer :: slash

        slash=last_path_separator(path)
        workspace=QTemporaryDir(path(:slash)//'.forcad-exchange.XXXXXX')
        error=''
        if(.not.workspace%isValid())then
            call workspace%delete()
            call exchange_error(2087,'export_geometry','Could not prepare a temporary export file.', &
                'Choose a writable destination directory.',error,diagnostic)
        end if
    end subroutine prepare_export

    subroutine finish_export(valid,output,path,workspace,error,issue,diagnostic)
        type(debug),intent(in) :: issue
        type(debug),optional,intent(out) :: diagnostic
        logical,intent(in) :: valid
        character(*),intent(in) :: output,path
        type(QTemporaryDir),intent(inout) :: workspace
        character(:),allocatable,intent(out) :: error
        type(file_metadata) :: metadata

        logical :: ready

        ready=valid.and.issue%ok
        if(ready)ready=inspect_path(output,metadata)
        if(ready)ready=is_regular_file(metadata).and.metadata%bytes>0
        if(.not.issue%ok)then
            if(present(diagnostic))diagnostic=issue
            error=trim(issue%get_message())
        else if(.not.ready)then
            call exchange_error(2088,'export_geometry','The exporter did not produce a usable file.', &
                'Check the selection, generated mesh and available storage.',error,diagnostic)
        else if(replace_file(output,path)/=0)then
            call exchange_error(2089,'export_geometry','Could not save the export at the selected destination.', &
                'Check the destination filename and write permissions.',error,diagnostic)
        else
            error=''
        end if
        call workspace%delete()
    end subroutine finish_export
end module studio_exchange
