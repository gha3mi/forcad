!> Sample the cyclic closed-end Lame solution on a conforming annulus. Units are mm and MPa.
module example_pressure_cylinder_callbacks
    use, intrinsic :: iso_fortran_env, only: int64
    use forcad_core, only: rk, hex_face_perimeters
    implicit none(type, external)
    private
    public :: sample_cylinder, bore, outer, height, nu, nv, nw, hoop, displacement, mises, faces, face_count, revision

    real(rk), parameter :: bore = 30, outer = 50, height = 80, pressure = 16
    real(rk), parameter :: young = 210000, poisson = 0.3_rk
    real(rk), parameter :: a = pressure*bore**2/(outer**2 - bore**2), b = a*outer**2
    integer, parameter :: nu = 32, nv = 8, nw = 16
    integer(int64) :: revision
    real(rk), allocatable :: hoop(:), displacement(:,:), mises(:)
    integer, allocatable :: faces(:)
    integer :: face_count

contains

    subroutine sample_cylinder(xyz, cells, node_offset, cell_offset, stamp)
        real(rk), intent(in) :: xyz(:,:)
        integer, intent(in) :: cells(:,:), node_offset, cell_offset
        integer(int64), intent(in) :: stamp
        logical, allocatable :: on_bore(:)
        real(rk) :: radial, center(2)
        integer :: i, n

        if (node_offset /= 0 .or. cell_offset /= 0) error stop "Expected a conforming mesh"
        revision = stamp
        n = size(xyz, 1)
        if (n /= 2*nu*(nv+1)*(nw+1)) error stop "The two axial seams must share nodes"

        ! The axial stress is A, radial stress A-B/r^2 and hoop stress A+B/r^2.
        allocate(hoop(n), displacement(n,3), on_bore(n))
        do i = 1, n
            on_bore(i) = abs(norm2(xyz(i,1:2))-bore) < 1e-8_rk
            radial = b/sum(xyz(i,1:2)**2)
            hoop(i) = a + radial
            displacement(i,:) = (1-2*poisson)*a*xyz(i,:)/young
            displacement(i,1:2) = displacement(i,1:2) + (1+poisson)*radial*xyz(i,1:2)/young
        end do
        if (abs(minval(hoop)-2*a) > 1e-8_rk .or. abs(maxval(hoop)-2*a-pressure) > 1e-8_rk) then
            error stop "The radial tractions at the two walls do not match the pressures"
        end if

        ! Sample equivalent stress at hex centers. The bore lies on the high V face.
        allocate(mises(size(cells,1)), faces(size(cells,1)))
        face_count = 0
        do i = 1, size(cells,1)
            center = sum(xyz(cells(i,:),1:2), dim=1)/8
            mises(i) = sqrt(3.0_rk)*b/sum(center**2)
            if (all(on_bore(cells(i,hex_face_perimeters(:,4))))) then
                face_count = face_count + 1
                faces(face_count) = i
            end if
        end do
        if (face_count /= 2*nu*nw) error stop "Incomplete bore surface"
    end subroutine sample_cylinder

end module example_pressure_cylinder_callbacks

!> Display the cyclic closed-end Lamé solution on a conforming annulus.
program example_pressure_cylinder
    use forcad_core, only: rk, volume, connection_t => connection, analysis_data
    use example_pressure_cylinder_callbacks, only: sample_cylinder, bore, outer, height, nu, nv, nw, &
        hoop, displacement, mises, faces, face_count, revision
    use forcad_studio, only: application, document_t => document, target_t => target, selection_t => selection
    implicit none(type, external)

    character(*), parameter :: output = "build/pressure-cylinder"
    real(rk), parameter :: eye(3) = [0.55_rk, -1.0_rk, 1.25_rk]
    real(rk), parameter :: z_axis(3) = [0, 0, 1]
    integer, parameter :: intervals = 24
    real(rk), parameter :: period = 4, pi = acos(-1.0_rk)

    type(application) :: studio
    type(document_t), pointer :: project
    type(target_t) :: grid
    type(selection_t) :: focus
    character(64) :: platform
    logical :: exists
    real(rk) :: low, high
    type(analysis_data) :: data
    type(volume) :: shell
    type(target_t) :: top, bottom, barrel
    type(selection_t) :: members
    type(connection_t) :: seams(2)
    real(rk) :: time, factor
    integer :: i

    inquire (file=output // ".fcad", exist=exists)
    if (exists) error stop "Move the existing " // output // ".fcad before regenerating it."

    call studio%initialize()
    if (.not. studio%err%ok) error stop studio%err%get_message()
    call studio%new_project()
    if (.not. studio%err%ok) error stop studio%err%get_message()
    project => studio%document()
    if (.not. associated(project)) error stop studio%err%get_message()
    call project%set_units(model="mm")
    if (.not. project%err%ok) error stop project%err%get_message()

    ! Negating both radii turns the second half by 180 degrees about Z.
    call shell%half_ring(0*z_axis, outer, bore, height)
    if (.not. shell%err%ok) error stop shell%err%get_message()
    call project%add(shell, top, "Upper half")
    if (.not. project%err%ok) error stop project%err%get_message()
    call shell%half_ring(0*z_axis, -outer, -bore, height)
    if (.not. shell%err%ok) error stop shell%err%get_message()
    call project%add(shell, bottom, "Lower half")
    if (.not. project%err%ok) error stop project%err%get_message()
    call members%add([top, bottom])
    call seams(1)%define(1, 2, 2, 1)
    call seams(2)%define(1, 1, 2, 2)
    call project%join(members, barrel, "Pressure cylinder", seams)
    if (.not. project%err%ok) error stop project%err%get_message()
    call project%generate_mesh(barrel, [nu, nv, nw], grid, conforming=.true.)
    if (.not. project%err%ok) error stop project%err%get_message()
    call project%visit_mesh(grid, sample_cylinder)
    if (.not. project%err%ok) error stop project%err%get_message()
    call project%add_set(grid, "Bore", "side", faces(:face_count), [(4, i=1,face_count)], revision)
    if (.not. project%err%ok) error stop project%err%get_message()

    ! Quasistatic cycle between full and quarter pressure. The linear solution
    ! scales with pressure, including displacements and cell stresses.
    call project%analysis(grid, data, revision, fields=[character(1) ::])
    if (.not. project%err%ok) error stop project%err%get_message()
    call data%add_field("Hoop stress", "node", hoop, "MPa")
    if (.not. data%err%ok) error stop data%err%get_message()
    call data%add_field("Displacement", "node", displacement, "mm")
    if (.not. data%err%ok) error stop data%err%get_message()
    call data%add_field("von Mises", "cell", mises, "MPa")
    if (.not. data%err%ok) error stop data%err%get_message()
    call data%append_step(0.0_rk)
    if (.not. data%err%ok) error stop data%err%get_message()
    do i = 1, intervals
        time = period*i/intervals
        factor = 0.625_rk + 0.375_rk*cos(2*pi*time/period)
        call data%update_field("Hoop stress", factor*hoop)
        if (.not. data%err%ok) error stop data%err%get_message()
        call data%update_field("Displacement", factor*displacement)
        if (.not. data%err%ok) error stop data%err%get_message()
        call data%update_field("von Mises", factor*mises)
        if (.not. data%err%ok) error stop data%err%get_message()
        call data%append_step(time)
        if (.not. data%err%ok) error stop data%err%get_message()
    end do
    deallocate(hoop, displacement, mises, faces)
    call project%set_series(grid, data, revision)
    if (.not. project%err%ok) error stop project%err%get_message()

    ! Fit the result mesh and keep the field legend clear of the model.
    call studio%refresh()
    if (.not. studio%err%ok) error stop studio%err%get_message()
    associate (view => studio%view)
        call view%set_layers(geometry=.false., meshes=.true., render=.false.)
        if (.not. view%err%ok) error stop view%err%get_message()
        call view%set_guides(grid=.false., edges=.false.)
        if (.not. view%err%ok) error stop view%err%get_message()
        call view%set_camera(eye=eye, target=0*z_axis, up=z_axis)
        if (.not. view%err%ok) error stop view%err%get_message()
        call view%set_field_view(grid, "Hoop stress", 1, "plasma", deformation="Displacement", scale=400.0_rk)
        if (.not. view%err%ok) error stop view%err%get_message()
        call view%field_view(lower=low, upper=high)
        if (.not. view%err%ok) error stop view%err%get_message()
        if (high <= low) error stop "Expected a varying field"
        call focus%add(grid)
        call view%fit(selection=focus)
        if (.not. view%err%ok) error stop view%err%get_message()
        call view%zoom(-1.5_rk)
        if (.not. view%err%ok) error stop view%err%get_message()
        call view%capture(output // ".png", max_dimension=1200)
        if (.not. view%err%ok) error stop view%err%get_message()
    end associate

    call project%save(output // ".fcad")
    if (.not. project%err%ok) error stop project%err%get_message()
    nullify(project)
    print "(a,2f12.5)", "Saved " // output // ".fcad and " // output // ".png. Display range ", low, high

    call get_environment_variable("QT_QPA_PLATFORM", platform)
    if (platform == "offscreen") then
        call studio%close()
    else
        call studio%view%set_time(0.0_rk, global_range=.true.)
        if (.not. studio%view%err%ok) error stop studio%view%err%get_message()
        call studio%view%play(loop=.true., interpolate=.true.)
        if (.not. studio%view%err%ok) error stop studio%view%err%get_message()
        call studio%run()
    end if
    if (.not. studio%err%ok) error stop studio%err%get_message()
end program example_pressure_cylinder
