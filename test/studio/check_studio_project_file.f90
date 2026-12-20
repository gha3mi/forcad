module forcad_test_studio_project_file
    use forunittest, only: unit_tests
    use qt_core_classes, only: QTemporaryDir
    use forcad, only: rk
    use studio_construction, only: construct_studio_primitive
    use studio_forcad, only: box_shape
    use studio_document, only: studio_document_t, document_has_changes
    use studio_project_file, only: save_project_document, open_project_document, reset_project_document
    use studio_single_patch, only: single_patch_name, single_patch_available
    use studio_units, only: unit_cm, unit_mm
    use studio_scene, only: refresh_studio_scene, get_studio_material, set_studio_material
    use studio_project_stream, only: integer_units, read_text
    use studio_fortran_export, only: export_project_fortran
    implicit none
    private
    public :: run_studio_project_file_tests

contains

    subroutine run_studio_project_file_tests(ut, ti, output_dir)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        character(*), intent(in) :: output_dir

        type(studio_document_t) :: doc, loaded
        type(QTemporaryDir) :: export_folder
        character(:), allocatable :: error, project, source
        character(256) :: line
        character(len('ForCAD Studio project')) :: signature
        integer :: rank, id, unit, status, file_version
        logical :: public_api, volume, depends_on_studio
        integer :: metadata(14), design_unit, position, bytes, rgb(3), opacity, metallic, roughness, flag
        character(:), allocatable :: records

        project = output_dir//'round trip.fcad'
        call reset_project_document(doc,.false.)
        doc%model_unit = unit_cm
        doc%display_unit = unit_mm
        call construct_studio_primitive(box_shape,'Saved solid', [0.0_rk, 0.0_rk, 0.0_rk], &
            [2.0_rk, 3.0_rk, 4.0_rk], rank, id, error, doc%patches)
        call save_project_document(doc, project, error, remember_path=.true.)
        call ut%test(ti)%check(name="FCAD saves to a path containing a space", group="studio_project_file", &
            res=len(error), expected=0)
        ti = ti + 1
        call ut%test(ti)%check(name="Saved model is clean", group="studio_project_file", &
            res=document_has_changes(doc), expected=.false.)
        ti = ti + 1
        call open_project_document(loaded, project, error)
        call ut%test(ti)%check(name="FCAD reopens in a separate document", group="studio_project_file", &
            res=len(error), expected=0)
        ti = ti + 1
        call ut%test(ti)%check(name="Project keeps length units", group="studio_project_file", &
            res=[loaded%model_unit, loaded%display_unit], expected=[unit_cm, unit_mm])
        ti = ti + 1
        call ut%test(ti)%check(name="Project keeps geometry identity", group="studio_project_file", &
            res=single_patch_name(3, id, catalog=loaded%patches)=='Saved solid', expected=.true.)
        ti = ti + 1

        open(newunit=unit, file=project, status='old', access='stream', form='unformatted', action='readwrite')
        read(unit) signature, file_version
        call ut%test(ti)%check(name="FCAD writes the version 2 header", group="studio_project_file", &
            res=signature=='ForCAD Studio project' .and. file_version==2, expected=.true.)
        ti = ti + 1
        ! A v1 document has the same independent patch, assembly and mesh
        ! records, immediately after the common header. No design field.
        read(unit) metadata, design_unit
        if (design_unit /= -1) error stop 'Unlinked geometry should have no design'
        inquire(unit, pos=position, size=bytes)
        allocate(character(bytes-position+1) :: records)
        read(unit) records
        write(unit,pos=1) signature, huge(file_version)
        close(unit)
        call open_project_document(loaded, project, error)
        call ut%test(ti)%check(name="FCAD rejects an unknown format version", group="studio_project_file", &
            res=index(error,'version or numeric encoding is unsupported')>0, expected=.true.)
        ti = ti + 1

        open(newunit=unit, file=output_dir//'v1.fcad', status='replace', access='stream', form='unformatted')
        write(unit) signature, 1, metadata, records
        close(unit)
        call open_project_document(loaded, output_dir//'v1.fcad', error)
        call ut%test(ti)%check(name="Version 1 geometry opens without inferred design links", group="studio_project_file", &
            res=len(error)==0 .and. .not.allocated(loaded%patches%design) .and. &
            single_patch_name(3,id,catalog=loaded%patches)=='Saved solid', expected=.true.)
        ti = ti + 1

        open(newunit=unit, file=output_dir//'invalid.fcad', status='replace', action='write')
        write(unit,'(a)') 'invalid project'
        close(unit)
        call open_project_document(loaded, output_dir//'invalid.fcad', error)
        call ut%test(ti)%check(name="Malformed project is rejected", group="studio_project_file", &
            res=len(error)>0, expected=.true.)
        ti = ti + 1
        call ut%test(ti)%check(name="Failed open preserves the current document", group="studio_project_file", &
            res=single_patch_available(3, id, catalog=loaded%patches), expected=.true.)
        ti = ti + 1
        export_folder = QTemporaryDir()
        if (.not.export_folder%isValid()) error stop 'Cannot create temporary Fortran export folder'
        source = export_folder%filePath('rebuild.f90')
        call export_project_fortran(loaded, source, error)
        call ut%test(ti)%check(name="Saved project exports as Fortran", group="studio_project_file", &
            res=len(error), expected=0)
        ti = ti + 1
        open(newunit=unit, file=source, status='old', action='read', iostat=status)
        public_api = .false.
        volume = .false.
        depends_on_studio = .false.
        if (status == 0) then
            do
                read(unit,'(a)', iostat=status) line
                if (status /= 0) exit
                public_api = public_api .or. index(line,'use forcad, only:')>0
                volume = volume .or. index(line,'call build_volume_')>0
                depends_on_studio = depends_on_studio .or. index(line,'use studio_')>0
            end do
            close(unit)
        end if
        call ut%test(ti)%check(name="Export rebuilds the solid through the public API", group="studio_project_file", &
            res=public_api .and. volume, expected=.true.)
        ti = ti + 1
        call ut%test(ti)%check(name="Export is independent of Studio modules", group="studio_project_file", &
            res=depends_on_studio, expected=.false.)
        ti = ti + 1
        call export_folder%delete()

        call refresh_studio_scene(doc%scene,doc%patches)
        call set_studio_material(doc%scene,3,id,[45,67,89],170,roughness=0)
        call save_project_document(doc,project,error)
        if(len(error)>0)error stop error
        call open_project_document(loaded,project,error)
        call get_studio_material(loaded%scene,3,id,rgb,opacity,metallic,roughness)
        call ut%test(ti)%check(name="An explicit zero finish survives separately from an unset property",group="studio_project_file", &
            res=len(error)==0.and.all(rgb==[45,67,89]).and.opacity==170.and.metallic==-1.and.roughness==0,expected=.true.)
        ti=ti+1
        open(newunit=unit,file=project,status='old',access='stream',form='unformatted',action='readwrite')
        read(unit) signature,file_version,metadata,design_unit,flag
        call read_text(unit,records,status)
        if(file_version/=3.or.status/=0.or.flag/=1)error stop 'Unexpected finish record header'
        inquire(unit,pos=position)
        write(unit,pos=position+5*integer_units)101
        close(unit)
        call open_project_document(loaded,project,error)
        call get_studio_material(loaded%scene,3,id,rgb,opacity,metallic,roughness)
        call ut%test(ti)%check(name="Out-of-range finish rejects the file without replacing the open project",group="studio_project_file", &
            res=len(error)>0.and.metallic==-1.and.roughness==0.and.all(rgb==[45,67,89]),expected=.true.)
        ti=ti+1
    end subroutine run_studio_project_file_tests

end module forcad_test_studio_project_file
