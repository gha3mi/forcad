module test_studio_fields
    use, intrinsic :: iso_fortran_env, only: int8,int64
    use forcad_core, only: rk, surface, multipatch_surface, connection_t => connection, analysis_data
    use forcad_studio, only: document_t => document, target_t => target, selection_t => selection
    use test_studio_checks, only: check_result,require_result
    use forunittest, only: unit_tests
    implicit none(type,external)
    private
    public :: run_field_tests
    integer, parameter, public :: field_checks=58
    character(*), parameter :: topic='studio_fields'
    real(rk), allocatable :: temperature(:),original(:,:)
    integer(int64) :: source_revision
    integer :: visits
    logical :: matches

contains

    ! A solver can consume the existing assembled arrays synchronously.
    subroutine read_mesh(points,cells,node_offset,cell_offset,revision)
        real(rk), intent(in) :: points(:,:)
        integer, intent(in) :: cells(:,:),node_offset,cell_offset
        integer(int64), intent(in) :: revision

        if(node_offset/=0.or.cell_offset/=0.or.any(shape(cells)/=[8,4]))return
        if(minval(cells)/=1.or.maxval(cells)/=15)return
        if(allocated(original))then
            matches=all(shape(original)==shape(points))
            if(matches)matches=maxval(abs(original-points))<1e-12_rk
            return
        end if
        source_revision=revision
        original=points
        temperature=points(:,1)+2*points(:,2)
    end subroutine

    subroutine read_part(points,cells,node_offset,cell_offset,revision)
        real(rk), intent(in) :: points(:,:)
        integer, intent(in) :: cells(:,:),node_offset,cell_offset
        integer(int64), intent(in) :: revision

        if(visits==0)source_revision=revision
        matches=matches.and.revision==source_revision.and.node_offset==9*visits.and.cell_offset==4*visits.and. &
            size(points,1)==9.and.all(shape(cells)==[4,4]).and.minval(cells)==1.and.maxval(cells)==9.and. &
            abs(minval(points(:,1))-visits)<1e-12_rk
        visits=visits+1
    end subroutine

    subroutine read_geometry(owner,revision)
        class(*), intent(in) :: owner
        integer(int64), intent(in) :: revision
        type(analysis_data) :: numbering

        visits=visits+1
        source_revision=revision
        select type(owner)
        type is(surface)
            call owner%analysis(numbering,shared=.true.)
            matches=numbering%entity_count('coefficient')==4
        type is(multipatch_surface)
            call owner%analysis(numbering,shared=.true.)
            matches=numbering%entity_count('coefficient')==6
        class default
            matches=.false.
        end select
    end subroutine

    subroutine inspect_results(data,revision)
        type(analysis_data), intent(in) :: data
        integer(int64), intent(in) :: revision

        matches=revision==source_revision.and.data%set_count()==1.and.data%step_count()==2.and. &
            data%field_count()==2.and.data%field_id('Flux')>0.and.data%set_size(data%set_id('Clamp'))==2
    end subroutine

    ! The indexed recording test also replaces the original file in place.
    subroutine truncate_copy(source,destination)
        character(*), intent(in) :: source,destination
        integer(int64) :: bytes
        integer(int8), allocatable :: partial(:)
        integer :: unit

        inquire(file=source,size=bytes)
        allocate(partial(bytes-1))
        open(newunit=unit,file=source,access='stream',form='unformatted',status='old',action='read')
        read(unit)partial
        close(unit)
        open(newunit=unit,file=destination,access='stream',form='unformatted',status='replace',action='write')
        write(unit)partial
        close(unit)
    end subroutine truncate_copy

    subroutine run_field_tests(ut,ti,folder)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        character(*), intent(in) :: folder
        type(document_t), target :: project,restored
        type(target_t) :: left,right,group,grid,other
        type(selection_t) :: members
        type(surface) :: panel
        type(connection_t) :: seam(1)
        type(analysis_data) :: data
        integer(int64) :: before,revision,first_set,renamed_set
        real(rk), allocatable :: values(:,:),value(:)
        integer, allocatable :: ids(:),sides(:)
        character(:), allocatable :: path
        logical :: accepted

        call project%initialize(folder)
        call panel%rectangle([1.0_rk,1.0_rk],[2,2])
        call project%add(panel,left,'Left')
        call panel%transform(offset=[1.0_rk,0.0_rk,0.0_rk])
        call project%add(panel,right,'Right')
        call members%add([left,right])
        call seam(1)%define(1,2,2,1,continuity=0)
        call project%join(members,group,'Panels',seam)
        call project%generate_mesh(group,[2,2],grid,conforming=.true.)
        visits=0
        matches=.false.
        call project%visit_geometry(left,read_geometry)
        call check_result(ut,ti,topic,'Borrow a single patch in its original IGA numbering',project%err%ok.and. &
            visits==1.and.matches.and.project%exists(left,source_revision))
        call project%visit_geometry(group,read_geometry)
        call check_result(ut,ti,topic,'Borrow the native joined owner with shared coefficients',project%err%ok.and. &
            visits==2.and.matches.and.project%exists(group,source_revision))
        call project%visit_geometry(grid,read_geometry)
        call check_result(ut,ti,topic,'Mesh targets never invoke a geometry callback',project%err%has_error().and.visits==2)
        call project%visit_mesh(grid,read_mesh)
        if(.not.require_result(ut,ti,topic,'Callback sees eight quads with a shared edge', &
            project%err%ok.and.allocated(temperature)))return
        revision=source_revision
        call check_result(ut,ti,topic,'The shared interface uses one global node number', &
            project%exists(grid,revision).and.size(original,1)==15.and. &
            maxval(abs(temperature-original(:,1)-2*original(:,2)))<1e-12_rk)
        call project%add_set(grid,'Support','side',[1,3],[1,1],revision)
        first_set=project%set_revision(grid)
        call project%add_field(grid,'T','node',temperature,'K',revision)
        call project%probe_field(grid,'T',8,value)
        if(.not.require_result(ut,ti,topic,'Probe the solver row by its one-based ID',project%err%ok))return
        call check_result(ut,ti,topic,'Nodal value matches the input',abs(value(1)-temperature(8))<1e-12_rk)
        before=project%revision()
        call project%update_field(grid,'T',temperature,revision+1)
        call check_result(ut,ti,topic,'Stale result rejected before mutation',project%err%has_error().and.project%revision()==before)
        call project%update_set(grid,'Support',[1,3],[1,5])
        call check_result(ut,ti,topic,'Invalid side leaves history intact',project%err%has_error().and.project%revision()==before)
        call project%update_field(grid,'T',temperature+10)
        call project%undo()
        call project%get_field(grid,'T',values)
        call check_result(ut,ti,topic,'One Undo restores the field',project%revision()==before.and. &
            maxval(abs(values(:,1)-temperature))<1e-12_rk)
        call project%redo()
        call project%get_field(grid,'T',values)
        call check_result(ut,ti,topic,'Redo restores the replacement',maxval(abs(values(:,1)-temperature-10))<1e-12_rk)
        call check_result(ut,ti,topic,'Field edits leave named input revisions unchanged',first_set>0.and. &
            project%set_revision(grid)==first_set.and.project%set_revision(group)==0)
        call project%rename_set(grid,'Support','Clamp')
        renamed_set=project%set_revision(grid)
        call project%undo()
        accepted=renamed_set/=first_set.and.project%set_revision(grid)==first_set
        call project%redo()
        call check_result(ut,ti,topic,'Undo and Redo restore the exact named input revisions', &
            accepted.and.project%set_revision(grid)==renamed_set)
        call project%remove_set(grid,'Clamp')
        accepted=project%set_revision(grid)/=renamed_set
        call project%undo()
        call check_result(ut,ti,topic,'Removing the last set invalidates its revision until Undo', &
            accepted.and.project%set_revision(grid)==renamed_set)
        call project%get_set(grid,'Clamp',ids,sides)
        if(.not.require_result(ut,ti,topic,'Undo a removal without changing the name',project%err%ok))return
        call check_result(ut,ti,topic,'Oriented sides survive history',all(ids==[1,3]).and.all(sides==1))
        call project%analysis(group,data,revision)
        call check_result(ut,ti,topic,'IGA uses six shared coefficients and two spans',data%entity_count('coefficient')==6.and. &
            data%entity_count('element')==2)
        call project%add_field(group,'U','coefficient',[0,1,0,1,2,2]*1.0_rk,'mm',revision)
        call check_result(ut,ti,topic,'A second source preserves the first input stamp',project%set_revision(grid)==renamed_set)
        call project%set_field_view(group,'U',mesh=grid)
        call check_result(ut,ti,topic,'Sample the NURBS field on the existing mesh',project%err%ok.and.project%mesh_count()==1)
        path=folder//'analysis.fcad'
        call project%save(path)
        accepted=project%err%ok.and..not.project%modified()
        call restored%open(path)
        if(.not.require_result(ut,ti,topic,'Load analysis records with the same project',accepted.and.restored%err%ok))return
        call restored%analysis(grid,data)
        call check_result(ut,ti,topic,'Field metadata and side sets round trip',data%field_unit(data%field_id('T'))=='K'.and. &
            data%set_side(data%set_id('Clamp'),2)==1)
        call restored%set_field_view(group,'U',mesh=grid)
        call check_result(ut,ti,topic,'Loaded coefficients bind to the reloaded source',restored%err%ok)
        call restored%remove_field(grid,'T')
        accepted=restored%modified()
        call restored%undo()
        call check_result(ut,ti,topic,'Undo returns to the saved state',accepted.and..not.restored%modified())
        call restored%get_field(grid,'Unknown',values)
        accepted=restored%err%has_error()
        call restored%analysis(grid,data,revision)
        call check_result(ut,ti,topic,'A failed lookup cannot poison later reads',accepted.and.restored%err%ok)
        call restored%add_field(grid,'Movement','node',original,'mm')
        call restored%set_field_view(grid,'T',deformation='Movement',scale=2.0_rk)
        accepted=restored%err%ok
        matches=.false.
        call restored%visit_mesh(grid,read_mesh)
        call check_result(ut,ti,topic,'Deformation preserves solver coordinates',accepted.and. &
            restored%err%ok.and.matches)
        call restored%generate_mesh(grid,[3,2],other,conforming=.true.)
        accepted=restored%err%ok.and..not.restored%exists(grid,revision)
        call restored%get_set(other,'Clamp',ids,sides)
        call check_result(ut,ti,topic,'Remeshing never transfers side IDs by index',restored%err%has_error())
        call restored%get_field(other,'T',values)
        call check_result(ut,ti,topic,'Remeshing detaches the old result',accepted.and.restored%err%has_error())
        call restored%undo()
        call restored%get_field(grid,'T',values)
        call check_result(ut,ti,topic,'Undo remeshing restores the original result',restored%err%ok.and. &
            restored%exists(grid,revision))
        call restored%import(path)
        if(.not.require_result(ut,ti,topic,'Import another copy of the project',restored%err%ok.and. &
            restored%mesh_count()==2))return
        call other%mesh(2)
        call restored%probe_field(other,'T',8,value)
        if(.not.require_result(ut,ti,topic,'Imported fields follow their new mesh IDs',restored%err%ok))return
        accepted=abs(value(1)-temperature(8)-10)<1e-12_rk
        call truncate_copy(path,folder//'incomplete-analysis.fcad')
        call restored%open(folder//'incomplete-analysis.fcad')
        accepted=accepted.and.restored%err%has_error()
        call restored%probe_field(other,'T',8,value)
        accepted=accepted.and.restored%err%ok.and.allocated(value)
        if(accepted)accepted=abs(value(1)-temperature(8)-10)<1e-12_rk
        call check_result(ut,ti,topic,'Reject truncated fields before replacing the document', &
            accepted.and.restored%mesh_count()==2)
        call check_series(ut,ti,folder,project,grid,group)
        deallocate(temperature,original)
        visits=0
        matches=.true.
        call project%generate_mesh(group,[2,2],other,conforming=.false.)
        call project%visit_mesh(other,read_part)
        call check_result(ut,ti,topic,'Each disjoint part keeps local indices with global offsets', &
            project%err%ok.and.visits==2.and.matches.and.project%exists(other,source_revision))
    end subroutine

    subroutine check_series(ut,ti,folder,project,grid,group)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        character(*), intent(in) :: folder
        type(document_t), target, intent(inout) :: project
        type(target_t), intent(in) :: grid,group
        type(document_t), target :: loaded,copy
        type(analysis_data) :: data
        type(target_t) :: imported
        integer(int64) :: before,revision
        real(rk), allocatable :: values(:,:),probe(:)
        character(:),allocatable :: path
        logical :: accepted

        ! Promote one field to a series, leaving the other field and side set
        ! under document ownership, even if a solver has changed its copies.
        call project%add_field(grid,'Flux','cell',temperature(:8),'W')
        call project%analysis(grid,data,revision,fields=['T'])
        call check_result(ut,ti,topic,'Export only the requested field with its numbering', &
            project%err%ok.and.data%field_count()==1.and.data%field_id('T')==1.and.data%set_count()==0)
        call project%analysis(grid,data,revision,snapshot=.true.)
        call data%update_field('Flux',temperature(:8)+123)
        call data%update_field('T',temperature)
        call data%append_step(1.0_rk,fields=['T'])
        call data%update_field('T',temperature+8)
        call data%append_step(3.0_rk)
        before=project%revision()
        call project%set_series(grid,data,revision+1)
        call check_result(ut,ti,topic,'A stale recording remains with the solver',project%err%has_error().and. &
            project%revision()==before.and.data%step_count()==2)
        call project%set_series(grid,data,revision)
        if(.not.require_result(ut,ti,topic,'Install a complete recording by ownership transfer',project%err%ok.and. &
            data%step_count()==0.and.project%revision()/=before))return
        source_revision=revision
        matches=.false.
        call project%visit_analysis(grid,inspect_results)
        call check_result(ut,ti,topic,'Scoped inspection includes stored sets and time history',project%err%ok.and.matches)
        call project%analysis(grid,data)
        call check_result(ut,ti,topic,'Unrecorded fields and oriented sets stay intact',data%step_count()==2.and. &
            abs(data%value(data%field_id('Flux'),3,1)-temperature(3))<1e-12_rk.and.data%set_side(data%set_id('Clamp'),2)==1)
        call project%undo()
        call project%analysis(grid,data)
        call check_result(ut,ti,topic,'One Undo restores the original static result',project%revision()==before.and. &
            data%step_count()==0.and.abs(data%value(data%field_id('T'),8,1)-temperature(8)-10)<1e-12_rk)
        call project%redo()
        call project%get_field(grid,'T',values,step=2)
        if(.not.require_result(ut,ti,topic,'Redo restores the full time axis',project%err%ok.and.allocated(values)))return
        call check_result(ut,ti,topic,'Redo restores every row of the second step',maxval(abs(values(:,1)-temperature-8))<1e-12_rk)
        before=project%revision()
        call project%remove_field(grid,'T')
        call check_result(ut,ti,topic,'A static edit cannot tear a recording apart',project%err%has_error().and. &
            project%revision()==before)
        call project%set_field_view(grid,'T',global_range=.true.)
        accepted=project%err%ok
        call project%set_time(time=2.0_rk,interpolate=.true.)
        accepted=accepted.and.project%err%ok
        call project%probe_field(grid,'T',8,probe)
        if(.not.require_result(ut,ti,topic,'A probe reads the displayed frame',accepted.and. &
            project%err%ok.and.allocated(probe)))return
        call check_result(ut,ti,topic,'Seeking interpolates without document edits',project%revision()==before.and. &
            abs(probe(1)-temperature(8)-4)<1e-12_rk)

        call project%analysis(group,data,revision,snapshot=.true.)
        call data%append_step(0.0_rk)
        call data%update_field('U',[0,1,0,1,2,2]*2.0_rk)
        call data%append_step(0.5_rk)
        call project%set_series(group,data,revision)
        if(.not.require_result(ut,ti,topic,'Install a second time axis on shared spline coefficients',project%err%ok))return
        path=folder//'recorded.fcad'
        call project%save(path)
        accepted=project%err%ok
        call loaded%open(path)
        if(.not.require_result(ut,ti,topic,'Open a project containing a time series',accepted.and.loaded%err%ok))return
        call loaded%analysis(grid,data)
        call check_result(ut,ti,topic,'A reopened series is indexed by time',data%is_indexed().and.data%step_count()==2.and. &
            abs(data%step_time(2)-3)<1e-12_rk)
        call loaded%analysis(grid,data,snapshot=.true.)
        call check_result(ut,ti,topic,'A snapshot omits history but retains the field schema',data%step_count()==0.and. &
            data%field_count()==2.and.data%set_count()==1)
        call loaded%set_field_view(group,'U',mesh=grid)
        accepted=loaded%err%ok
        call loaded%set_time(step=2)
        accepted=accepted.and.loaded%err%ok
        call loaded%probe_field(group,'U',6,probe)
        if(.not.require_result(ut,ti,topic,'Seek on a shared coefficient field after loading',accepted.and. &
            loaded%err%ok.and.allocated(probe)))return
        call check_result(ut,ti,topic,'The second owner uses its own numbering and timeline',abs(probe(1)-4)<1e-12_rk)
        before=loaded%revision(group)
        call loaded%generate_mesh(grid,[3,2],imported,conforming=.true.)
        accepted=loaded%err%ok.and.loaded%revision(group)==before
        call loaded%probe_field(group,'U',6,probe)
        if(.not.require_result(ut,ti,topic,'New display sampling preserves the current IGA frame', &
            accepted.and.loaded%err%ok.and.abs(probe(1)-4)<1e-12_rk))return
        call loaded%set_time(step=1)
        accepted=loaded%err%ok
        call loaded%undo()
        accepted=accepted.and.loaded%err%ok.and..not.loaded%modified()
        call loaded%set_time(step=2)
        call check_result(ut,ti,topic,'Undo resamples the original display mesh and keeps playback available', &
            accepted.and.loaded%err%ok)
        call loaded%rename_set(grid,'Clamp','Longer name changes stream offsets')
        call loaded%save(path)
        accepted=loaded%err%ok
        call loaded%probe_field(grid,'T',8,probe,step=1)
        if(.not.require_result(ut,ti,topic,'Saving over an indexed project refreshes its offsets',accepted.and. &
            loaded%err%ok.and.allocated(probe)))return
        call check_result(ut,ti,topic,'The first step survives an atomic replacement',abs(probe(1)-temperature(8))<1e-12_rk)
        call copy%initialize(folder)
        call copy%import(path)
        if(.not.require_result(ut,ti,topic,'Import a complete recorded result',copy%err%ok))return
        call imported%mesh(1)
        call loaded%analysis(grid,data,revision,snapshot=.true.)
        call data%append_step(5.0_rk,fields=['T'])
        call loaded%set_series(grid,data,revision)
        accepted=loaded%err%ok
        call loaded%save(path)
        accepted=accepted.and.loaded%err%ok
        call loaded%undo()
        call loaded%probe_field(grid,'T',8,probe,step=2)
        if(.not.require_result(ut,ti,topic,'Undo after saving a replacement restores the previous recording', &
            accepted.and.loaded%err%ok.and.allocated(probe)))return
        call check_result(ut,ti,topic,'Undo never reads obsolete stream offsets',abs(probe(1)-temperature(8)-8)<1e-12_rk)
        call truncate_copy(path,path)
        call copy%open(path)
        accepted=copy%err%has_error()
        call copy%probe_field(imported,'T',8,probe,time=2.0_rk,interpolate=.true.)
        if(.not.require_result(ut,ti,topic,'A truncated series cannot replace the imported copy',accepted.and. &
            copy%err%ok.and.allocated(probe)))return
        call check_result(ut,ti,topic,'Imported results are independent of their source file', &
            abs(probe(1)-temperature(8)-4)<1e-12_rk)
    end subroutine
end module test_studio_fields
