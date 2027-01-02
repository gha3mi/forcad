module test_studio_gallery
    use forunittest, only: unit_tests
    use qt, only: QImage, QToolButton, QAbstractButton, QStackedWidget
    use forcad_core, only: rk
    use forcad_studio, only: document_t => document, target_t => target
    use forcad_studio_commands, only: studio_samples
    use forcad_studio_project_widgets, only: build_project_home
    use forcad_studio_state, only: studio_t, initialize_state
    use forcad_studio_storage_paths, only: studio_sample_path
    use test_studio_checks, only: check_result
    implicit none(type, external)
    private

    type :: sample_edit
        character(16) :: key, dimension, expression
        character(24) :: component
    end type sample_edit

    ! Independent of the tile order. Probe one moving part of each project.
    type(sample_edit), parameter :: edits(*) = [ &
        sample_edit("chess",   "RookHeight",  "62 mm",  "White Rook a1 1"), &
        sample_edit("robot",   "Shoulder",    "99 deg", "Grip pad 1"), &
        sample_edit("formula", "RearFlap",    "11 deg", "Rear flap"), &
        sample_edit("villa",   "ScreenAngle", "65 deg", "Sun screen 1"), &
        sample_edit("guitar",  "BodyWidth",   "360 mm", "Bass back"), &
        sample_edit("station", "ArrayTilt",   "35 deg", "Wing spar 1 part 1")]
    character(*), parameter :: check_group = "studio_gallery"
    logical :: wired(size(studio_samples))
    integer, parameter, public :: gallery_checks = 4 + size(edits)
    public :: run_gallery_tests

contains

    subroutine run_gallery_tests(ut, ti, output_dir)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        character(*), intent(in) :: output_dir
        type(studio_t), target :: studio
        type(QToolButton) :: tile
        type(QImage) :: image
        integer :: i
        logical :: present_tiles, thumbnails, captions

        call initialize_state(studio)
        studio%pages = QStackedWidget()
        wired = .false.
        call build_project_home(studio, check_connection)
        present_tiles = size(studio_samples) == size(edits)
        thumbnails = .true.
        captions = .true.
        do i = 1, size(studio_samples)
            associate(sample => studio_samples(i))
                call studio%home_page%findChild("studioSample_"//trim(sample%key), tile)
                present_tiles = present_tiles .and. count(edits%key == sample%key) == 1 .and. &
                    count(studio_samples%key == sample%key) == 1 .and. count(studio_samples%command == sample%command) == 1
                if (tile%isNull()) then
                    present_tiles = .false.
                    cycle
                end if
                image = QImage(studio_sample_path("previews/"//trim(sample%key)//".png"))
                thumbnails = thumbnails .and. .not. image%isNull() .and. image%width()*5 == image%height()*8
                captions = captions .and. tile%text() == sample%title .and. tile%accessibleName() == sample%title .and. &
                    tile%accessibleDescription() == sample%description
                call image%delete()
            end associate
        end do
        call check_result(ut, ti, check_group, "Each bundled project has exactly one Home command", present_tiles)
        call check_result(ut, ti, check_group, "Bundled sample previews decode in Qt at 8:5", thumbnails)
        call check_result(ut, ti, check_group, "Sample labels and accessibility match the registry", captions)
        call check_result(ut, ti, check_group, "Each sample dispatches its own command", all(wired))
        call studio%pages%delete()

        do i = 1, size(edits)
            call check_result(ut, ti, check_group, trim(edits(i)%key)//" opens with connected meshes and an undoable "// &
                trim(edits(i)%dimension)//" edit", editable_sample(edits(i), output_dir))
        end do
    end subroutine run_gallery_tests

    subroutine check_connection(button, studio, command)
        class(QAbstractButton), intent(inout) :: button
        type(studio_t), intent(inout), target :: studio
        integer, intent(in) :: command
        integer :: i
        do i=1, size(studio_samples)
            if (command == studio_samples(i)%command) wired(i) = &
                .not.studio%home_page%isNull().and.button%text()==studio_samples(i)%title
        end do
    end subroutine check_connection

    logical function editable_sample(edit, directory) result(ok)
        type(sample_edit), intent(in) :: edit
        character(*), intent(in) :: directory
        type(document_t), target :: project
        type(target_t) :: mesh, group, patch
        real(rk), parameter :: uvw(3) = [0.25_rk, 0.65_rk, 0.75_rk]
        real(rk) :: before(3), after(3)
        character(:), allocatable :: label, name, expression, value, path
        integer :: i, j
        logical :: driving

        ok = .false.
        path = studio_sample_path(trim(edit%key)//".fcad")
        if (len(path) == 0) return
        call project%open(path)
        if (.not. project%err%ok) return
        ! Only edit a private copy. Its Undo records must stay in the test directory.
        call project%save(directory//"sample-"//trim(edit%key)//".fcad")
        if (.not. project%err%ok .or. project%mesh_count() == 0) return
        do i = 1, project%mesh_count()
            call mesh%mesh(i)
            group = project%mesh_source(mesh)
            if (.not. project%validate(group)) return
            if (project%connection_count(group) < 1) return
        end do

        ! The first driving parameter is the documented entry point of each sample.
        call project%dimension(1, name, expression, value, driving)
        if (.not. project%err%ok) return
        if (.not. driving .or. name /= edit%dimension) return
        i = 0
        groups: do
            i = i + 1
            call group%multipatch(i)
            if (.not. project%exists(group)) return
            do j = 1, project%member_count(group)
                call project%member(group, j, patch)
                if (.not. project%err%ok) return
                call project%inspect(patch, label)
                if (.not. project%err%ok) return
                if (label == edit%component) exit groups
            end do
        end do groups

        call project%probe(patch, uvw, before)
        if (.not. project%err%ok) return
        call project%set_expression(1, trim(edit%expression))
        if (.not. project%err%ok .or. .not. project%modified()) return
        call project%probe(patch, uvw, after)
        if (.not. project%err%ok .or. norm2(after-before) < 1.0e-5_rk) return
        call project%undo()
        if (.not. project%err%ok .or. project%modified()) return
        call project%probe(patch, uvw, after)
        ok = project%err%ok .and. norm2(after-before) < 1.0e-7_rk
    end function editable_sample

end module test_studio_gallery
