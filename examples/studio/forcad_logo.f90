!> Receive the generated conforming mesh for the edge treatment in the PNG.
module forcad_logo_mesh
    use, intrinsic :: iso_fortran_env, only: int64
    use forcad_core, only: mesh, rk
    implicit none(type, external)
    private
    public :: hex, read_mesh
    type(mesh) :: hex
contains
    subroutine read_mesh(nodes, elements, node_offset, cell_offset, stamp)
        real(rk), intent(in) :: nodes(:,:)
        integer, intent(in) :: elements(:,:), node_offset, cell_offset
        integer(int64), intent(in) :: stamp
        if (stamp<0 .or. node_offset/=0 .or. cell_offset/=0) error stop "Expected a single connected mesh"
        hex%points = nodes
        hex%cells = elements
    end subroutine read_mesh
end module forcad_logo_mesh

!> A single set of editable NURBS letters rendered twice, with a transparent film.
program forcad_logo
    use forcad_logo_mesh, only: hex, read_mesh
    use, intrinsic :: iso_fortran_env, only: real32, dp => real64, int64
    use forcad_core, only: rk, surface, curve, volume, mesh, diagnostic, model_t => model, &
        frame_t => frame, connection, hex_face_perimeters, algebra
    use forcad_studio, only: application, document_t => document, selection_t => selection, target
    use forcad_render, only: material, scene, camera_t => camera, renderer, render_settings, image, environment, &
        surface_sample, texture, texture_mapping, projection_planar, light_t => light, light_rectangle
    implicit none(type, external)

    ! Dimensions in mm. Use the same outlines and satin finish in both layouts.
    real(rk), parameter :: letter_height = 1374, thickness = 160, gap = 130, row_gap = 347, mesh_pitch = 100
    real(rk), parameter :: pi = acos(-1.0_rk), marker_radius = 15.5_rk, rail_radius = 2.55_rk
    real(rk), parameter :: groove_width = 6.5_rk, edge_radius = 2.2_rk
    integer, parameter :: long_edge = 4096, samples = 16
    real(rk), parameter :: cap = 1374, depth = 160, fillet = 16, lip = 16
    real(rk), parameter :: o_start = 1354, r_start = o_start+1092+78, for_width = r_start+936+2*fillet
    ! Align the glyph bounds, including the control points on either side of C.
    real(rk), parameter :: c_start = marker_radius-74, a_start = c_start+1350+marker_radius+86+29
    real(rk), parameter :: d_start = a_start+1485+96-47, cad_width = d_start+1556+lip
    real(dp), parameter :: tilt = 8.5_dp*pi/180, yaw = 2.5_dp*pi/180
    real(dp), parameter :: eye(3) = [sin(yaw)*cos(tilt),-sin(tilt),cos(yaw)*cos(tilt)]
    ! Align the camera's vertical axis perpendicular to the horizontal font baseline.
    real(dp), parameter :: up(3) = [0.0_dp, eye(3), -eye(2)]
    integer, parameter :: max_parts = 640
    character(24), parameter :: groups(7) = [character(24) :: "F", "o", "r", "C", "C control net", "A", "D"]
    integer, parameter :: titanium(3) = [129,139,150], purple(3) = [115,79,150]
    type(material), parameter :: violet = material(rgb=purple, roughness=0.385_dp, specular=0.145_dp)
    type(material), parameter :: satin = material(rgb=purple, roughness=0.24_dp, specular=0.6_dp)
    type(material), parameter :: machined = material(rgb=titanium, metallic=0.84_dp, roughness=0.31_dp)
    type(material), parameter :: graphite = material(rgb=[49,59,70], metallic=0.36_dp, roughness=0.54_dp)
    type(material), parameter :: steel = material(rgb=[194,202,210], metallic=0.94_dp, roughness=0.19_dp, reflection=0.09_dp)
    type(material), parameter :: wire = material(rgb=[65,75,86], metallic=0.65_dp, roughness=0.38_dp)
    type(material), parameter :: rear = material(rgb=[81,91,100], metallic=0.40_dp, roughness=0.53_dp)
    type(material), parameter :: alloy = material(rgb=titanium, metallic=0.93_dp, roughness=0.25_dp, &
        anisotropy=0.56_dp, clearcoat=0.13_dp, reflection=0.045_dp)
    character(*), parameter :: grain = "0.74+0.19*noise(6*u,205*v)+0.07*noise(16*u,118*v)"
    integer, parameter :: texture_size = 512
    type(texture_mapping), parameter :: brush = texture_mapping(projection=projection_planar, &
        scale=[0.78_dp, 0.45_dp]*letter_height, angle=0.045_dp)
    type(environment), parameter :: studio_sky = environment(enabled=.true., diffuse=.true., specular=.true.)
    real(real32), allocatable :: sky(:,:,:)
    type(light_t) :: lights(4)
    character(16), parameter :: lamp_names(4) = [character(16) :: "Soft key", "Front fill", "Rear strip", "Ceramic key"]
    type(mesh), allocatable :: parts(:)
    type(material), allocatable :: finishes(:)
    type(application) :: studio
    type(model_t), allocatable :: design
    type(connection) :: joints(15)
    type(diagnostic) :: issue
    integer :: count, group, last(0:7), sampling(3, max_parts), net_finish(max_parts)
    real(rk), parameter :: tolerance = 1e-6_rk
    real(rk) :: edges_xy(2, 2, 2048)
    integer :: n_edges
    character(40) :: names(max_parts), matrix(3, 3), offset(3)
    real(rk) :: origin(3), factor
    logical :: ok

    call studio%initialize()
    call check(studio%err)
    call studio_reflections()
    call wordmark(.false., "build/ForCAD-horizontal.png")
    call wordmark(.true., "build/ForCAD-vertical.png")
    call studio%close()
    call check(studio%err)

contains

    subroutine check(problem)
        type(diagnostic), intent(in) :: problem
        if (.not. problem%ok) error stop problem%get_message()
    end subroutine check

    function length_mm(length) result(text)
        real(rk), intent(in) :: length
        character(:), allocatable :: text
        character(32) :: buffer
        write(buffer, "(f0.3,a)") length, " mm"
        text = trim(buffer)
    end function length_mm

    subroutine wordmark(stacked, path)
        logical, intent(in) :: stacked
        character(*), intent(in) :: path
        type(scene), target :: model
        type(camera_t) :: lens
        type(renderer) :: engine
        type(render_settings) :: settings
        type(image) :: output
        integer :: width, height
        type(texture) :: metal(1)
        type(surface_sample) :: finish(1)
        character(:), allocatable :: error
        integer :: status
        type(frame_t) :: datum
        real(rk) :: start
        logical :: exists
        character(:), allocatable :: file
        integer(int64), parameter :: budget = 512_int64 * 1024**2

        file = path(:len(path)-4)//".fcad"
        inquire(file=file, exist=exists)
        if (exists) error stop "Move the existing "//file//" before regenerating it."
        inquire(file=path, exist=exists)
        if (exists) error stop "Move the existing "//path//" before regenerating it."
        allocate(parts(max_parts), finishes(max_parts), design)
        call design%set_frame("Baseline", datum)
        call design%set_parameter("Height", length_mm(letter_height))
        call design%set_parameter("Depth", length_mm(thickness))
        call design%set_parameter("Gap", length_mm(merge(row_gap, gap, stacked)))
        call check(design%err)
        matrix = "0"
        matrix(2, 2) = "Height / ("//length_mm(cap)//")"
        matrix(1, 1) = matrix(2, 2)

        ! Leave the glyph proportions intact when matching the two row widths.
        factor = merge(cad_width/for_width, 1.0_rk, stacked)
        call studio_lights(stacked)
        matrix(3, 3) = "Depth / ("//length_mm(depth)//")"
        offset = "0 mm"
        if (stacked) offset(2) = "Gap"
        count = 0
        last(0) = 0
        n_edges = 0
        origin = [fillet*factor, merge(cap, 0.0_rk, stacked), 0.0_rk]
        group = 1
        call letter_f()
        call round_edges(fillet)
        group = 2
        origin(1) = (fillet+o_start)*factor
        call letter_o()
        call round_edges(fillet)
        group = 3
        origin(1) = (fillet+r_start)*factor
        call letter_r()
        call round_edges(fillet)

        offset = "0 mm"
        if (.not. stacked) offset(1) = "Gap"
        start = merge(0.0_rk, for_width, stacked)
        origin = [start + c_start, 0.0_rk, 0.0_rk]
        factor = 1
        group = 4
        call letter_c()
        origin(1) = start + a_start
        group = 6
        call letter_a()
        origin(1) = start + d_start
        group = 7
        call letter_d()
        call round_edges(lip)
        call publish(file)
        deallocate(design)

        allocate(metal(1)%pixels(texture_size, texture_size))
        call metal(1)%sample_field(grain, metal(1)%pixels, error)
        if (len(error) > 0) error stop error
        call metal(1)%prepare(status, issue)
        if (status /= 0) error stop issue%get_message()
        call finish(1)%binding%bind(1, brush, [2, 2])
        call frame_artwork(lens, stacked, width, height)
        call model%build(parts(:count), finishes(:count), ok, issue, bindings=finish%binding)
        if (.not. ok) error stop issue%get_message()
        deallocate(parts, finishes)
        call model%set_environment(studio_sky, ok, pixels=sky, diagnostic=issue)
        if (.not. ok) error stop issue%get_message()
        call model%set_lights(lights, lens, metres_per_unit=0.001_dp, ok=ok, diagnostic=issue)
        if (.not. ok) error stop issue%get_message()
        ! The panorama supplies diffuse irradiance. Sample a different part of each softbox
        ! on each pass and reserve the diffuse ray for contact shadows in the engraving.
        settings = render_settings(samples=samples, stratified=.true., bounces=0, transparent_background=.true., &
            occlusion=0.035_dp*letter_height, area_budget=1, intensity=0.10_dp, compression=0.45_dp)
        call engine%render(model, lens, output, settings, width, height, budget, 8, ok, issue, images=metal)
        if (.not. ok) error stop issue%get_message()
        call output%save(path, ok, issue, display=settings)
        if (.not. ok) error stop issue%get_message()
        print "(a,i0,a,i0,a,i0,a)", path//"  ", width, " x ", height, "  ", model%count(), " quads"
    end subroutine wordmark

    ! Publish editable features, then sample the very same geometry for the PNG.
    subroutine publish(file)
        character(*), intent(in) :: file
        character(24), parameter :: title(7) = [character(24) :: "Fortran purple", "Fortran purple", "Fortran purple", &
            "Machined titanium", "Steel", "Machined titanium", "Brushed titanium"]
        type(material), parameter :: palette(7) = [violet, violet, violet, machined, steel, machined, alloy]
        type(material), parameter :: lattice(3) = [steel, wire, rear]
        character(24), parameter :: lattice_names(3) = [character(24) :: "Steel", "Control lines", "Back lattice"]
        type(document_t), pointer :: project
        type(document_t), target :: saved
        type(environment) :: saved_sky
        type(image) :: panorama
        integer :: unit, pixels(2)
        type(material) :: brushed
        type(selection_t) :: added, members, subset(3), trim_edges(2)
        type(target) :: assembly, grid
        integer :: pitch_id
        type(surface) :: face
        type(volume) :: body
        integer :: i, j, k

        call studio%new_project()
        call check(studio%err)
        project => studio%document()
        call project%set_units(model="mm")
        call check(project%err)
        ! Studio imports the generated radiance once and embeds it in the document.
        call panorama%write_hdr(file//".hdr", sky, ok, issue)
        if (.not. ok) error stop issue%get_message()
        call project%set_environment(studio_sky, path=file//".hdr")
        open(newunit=unit, file=file//".hdr", status="old", access="stream", form="unformatted")
        close(unit, status="delete")
        call check(project%err)
        do i = 1, size(lights)
            call project%set_light(trim(lamp_names(i)), lights(i))
            call check(project%err)
        end do
        brushed = alloy
        brushed%channel(1) = 4
        brushed%strength(1) = 0.31_dp
        call project%add(design, names(:count), added)
        call check(project%err)
        do j = 1, size(groups)
            call members%clear()
            do i = last(j-1)+1, last(j)
                ! The rounded borders are surfaces, separate from the volume multipatches.
                finishes(i) = palette(j)
                if (j <= 4 .and. sampling(3,i) == 0) then
                    call trim_edges(merge(1,2,j <= 3))%add(added%at(i))
                    if (j <= 3) finishes(i) = satin
                else
                    call members%add(added%at(i))
                end if
                if (j == 5) then
                    k = net_finish(i)
                    call subset(k)%add(added%at(i))
                    finishes(i) = lattice(k)
                else if (j == 7) then
                    finishes(i) = brushed
                    finishes(i)%binding = 1
                    finishes(i)%width = sampling(1,i)
                end if
                if (sampling(3, i) > 0) then
                    call project%geometry(added%at(i), body)
                    call check(project%err)
                    call parts(i)%generate(body, sampling(:, i), ok, issue)
                else
                    call project%geometry(added%at(i), face)
                    call check(project%err)
                    call parts(i)%generate(face, sampling(:2, i), ok, issue)
                end if
                if (.not. ok) error stop issue%get_message()
            end do
            if (j == 5) then
                do k = 1, size(lattice)
                    call project%set_material(subset(k), lattice(k), trim(lattice_names(k)))
                    call check(project%err)
                end do
            else if (j == 2 .or. j == 3 .or. j == 6) then
                call project%assign_material(members, trim(title(j)))
            else
                call project%set_material(members, palette(j), trim(title(j)))
            end if
            call check(project%err)
            if (j == 7) then
                call project%set_texture(trim(title(j)), field=grain, mapping=brush, pixels=texture_size)
                call check(project%err)
                ! The roughness channel must be bound after its source texture exists.
                call project%set_material(members, brushed, trim(title(j)))
                call check(project%err)
            end if
            if (j == 6) then
                call project%join(members, assembly, "A", joints)
                call check(project%err)
                call project%add_parameter("MeshPitch", length_mm(mesh_pitch), "length", pitch_id)
                call check(project%err)
                call project%generate_mesh(assembly, mesh=grid, conforming=.true., synchronize=.true., &
                    target_expression="MeshPitch")
                call check(project%err)
                call project%visit_mesh(grid, read_mesh)
                call check(project%err)
                call engraved_mesh()
            else
                call project%join(members, assembly, trim(groups(j)))
                call check(project%err)
            end if
        end do
        call project%set_material(trim_edges(1), satin, "Purple satin")
        call check(project%err)
        call project%join(trim_edges(1), assembly, "For edge finish")
        call check(project%err)
        call project%assign_material(trim_edges(2), trim(title(4)))
        call check(project%err)
        call project%join(trim_edges(2), assembly, "C edge finish")
        call check(project%err)
        call studio%refresh()
        call check(studio%err)
        associate(view=>studio%view)
            call view%set_layers(geometry=.true., meshes=.true., render=.true.)
            call check(view%err)
            call view%set_guides(grid=.false., edges=.false.)
            call check(view%err)
            call view%set_camera(eye=eye, target=[0.0_dp, 0.0_dp, 0.0_dp], up=up)
            call check(view%err)
            call view%fit(around_panels=.false.)
            call check(view%err)
        end associate
        call project%save(file)
        call check(project%err)
        nullify(project)
        call saved%open(file)
        call check(saved%err)
        call saved%environment(saved_sky, pixels=pixels)
        call check(saved%err)
        if (.not. saved_sky%enabled .or. any(pixels /= [size(sky,2),size(sky,3)])) error stop "Missing studio environment"
        if (saved%mesh_count()/=1) error stop "Missing mesh on A"
        print "(a,i0,a,i0,a)", file//"  ",saved%count(3), " volumes, ",saved%count(2), " surfaces"
    end subroutine publish

    ! Keep the conforming mesh intact. Each exposed quad has a rounded land above a graphite bed.
    subroutine engraved_mesh()
        integer, parameter :: steps = 4
        real(rk), parameter :: half_gap = groove_width/2, profile_width = half_gap+edge_radius
        integer, allocatable :: owners(:), sides(:)
        real(rk) :: corners(4,3), inside(3), jacobian, ratio, a(3), b(3), la, lb, normal(3)
        real(rk) :: theta, inset, height, sine, scale
        integer :: i, j, k, row, ring, side, next, nodes(8)
        do i = 1, size(hex%cells,1)
            call hex%quality(i, jacobian, ratio, ok)
            if (.not. ok .or. jacobian <= 0) error stop "Invalid element in A"
        end do
        print "(a,i0)", "A hexahedra ", size(hex%cells,1)
        call hex%exterior(owners, sides, ok)
        if (.not. ok) error stop "Invalid mesh on A"
        finishes(last(5)+1:last(6)) = graphite
        count = count+1
        finishes(count) = machined
        associate(tiles=>parts(count))
            allocate(tiles%points(4*(steps+1)*size(owners),3), tiles%cells((4*steps+1)*size(owners),4))
            do i = 1, size(owners)
                nodes = hex%cells(owners(i),:)
                corners = hex%points(nodes(hex_face_perimeters(:,sides(i))),:)
                inside = sum(hex%points(nodes,:),dim=1)/8
                k = 4*(steps+1)*(i-1)
                row = (4*steps+1)*(i-1)
                do j = 1, 4
                    a = corners(modulo(j-2,4)+1,:) - corners(j,:)
                    b = corners(modulo(j,4)+1,:) - corners(j,:)
                    la = norm2(a)
                    lb = norm2(b)
                    a = a/la
                    b = b/lb
                    normal = algebra%cross(a,b)
                    if (dot_product(normal,corners(j,:)-inside)<0) normal = -normal
                    sine = norm2(normal)
                    if (sine <= epsilon(la)) error stop "Collapsed corner in A"
                    normal = normal/sine
                    ! Limit the entire roundover together on short or skew edges.
                    scale = min(letter_height/cap, 0.28_rk*min(la,lb)*sine/profile_width)
                    next = mod(j,4)+1
                    do ring = 0, steps
                        theta = 0.5_rk*pi*ring/steps
                        inset = scale*(half_gap + edge_radius*(1-cos(theta)))/sine
                        height = scale*edge_radius*sin(theta)
                        side = k+4*ring
                        tiles%points(side+j,:) = corners(j,:) + inset*(a+b) + height*normal
                        if (ring == steps) cycle
                        tiles%cells(row+4*ring+j,:) = side+[j,next,4+j,4+next]
                    end do
                end do
                tiles%cells(row+4*steps+1,:) = k+4*steps+[1,2,4,3]
            end do
        end associate
        call hex%clear()
    end subroutine engraved_mesh

    ! Fit the orthographic film to the projected model, including trim, poles and grooves.
    subroutine frame_artwork(lens, stacked, width, height)
        type(camera_t), intent(out) :: lens
        logical, intent(in) :: stacked
        integer, intent(out) :: width, height
        real(dp) :: low(2), high(2), span(2), xy(2), center(3)
        integer :: i, j

        center = [0.0_dp,0.0_dp,-0.5_dp*thickness]
        call lens%look_at(center+eye, center, up, ok, issue)
        if (.not. ok) error stop issue%get_message()
        low = huge(1.0_dp)
        high = -low
        do i = 1, count
            do j = 1, size(parts(i)%points,1)
                xy = matmul(lens%basis(:2,:),parts(i)%points(j,:)-center)
                low = min(low,xy)
                high = max(high,xy)
            end do
        end do
        span = high-low
        lens%center = center+matmul(transpose(lens%basis(:2,:)),(high+low)/2)
        lens%radius = maxval(span)
        width = long_edge
        height = merge(width, nint(width*(span(2)+0.16_dp*letter_height)/span(1)), stacked)
        lens%screen = [width,height]*0.5_dp
        lens%scale = minval([width,height]/span)/1.074_dp
    end subroutine frame_artwork

    ! The same physical emitters are stored in the project and used for the transparent film.
    subroutine studio_lights(stacked)
        logical, intent(in) :: stacked
        real(dp) :: center(3), span

        span = cad_width*letter_height/cap
        center = [span/2, letter_height/2, 0.0_dp]
        if (.not. stacked) center(1) = center(1)+for_width*letter_height/cap + gap
        lights(1) = softbox(center,span,[-0.27_dp,0.226_dp,0.55_dp],0.61_dp,0.127_dp,4.35_dp)
        lights(2) = softbox(center,span,[0.64_dp,-0.36_dp,0.62_dp],0.31_dp,0.57_dp,0.63_dp)
        lights(3) = softbox(center,span,[0.32_dp,0.59_dp,-0.18_dp],1.08_dp,0.14_dp,5.6_dp)
        span = letter_height*factor
        center = [0.5_dp*span,0.54_dp*span,0.0_dp]
        if (stacked) center(2) = center(2) + letter_height + row_gap
        lights(4) = softbox(center,span,[-0.12_dp,0.69_dp,0.86_dp],1.57_dp,0.52_dp,2.25_dp)
    end subroutine studio_lights

    pure function softbox(center, span, location, width, height, power) result(box)
        real(dp), intent(in) :: center(3), span, location(3), width, height, power
        type(light_t) :: box
        box = light_t(kind=light_rectangle, position=center+location*span, direction=-location, &
            width=width*span, height=height*span, intensity=power, temperature=5500.0_dp, shadows=.true., samples=samples)
    end function softbox

    ! A neutral studio with broad diffusion panels and dark flags, sampled in world space.
    subroutine studio_reflections()
        integer :: i, j
        real(dp) :: theta, phi, x, y, z, energy, u, v

        allocate(sky(3,512,256))
        do j = 1, size(sky,3)
            theta = (j-0.5_dp)*pi/size(sky,3)
            do i = 1, size(sky,2)
                phi = ((i-0.5_dp)/size(sky,2)-0.5_dp)*2*pi
                x = sin(theta)*cos(phi)
                y = sin(theta)*sin(phi)
                z = cos(theta)
                u = 0.976_dp*x + 0.218_dp*y
                v = 0.976_dp*y - 0.218_dp*x
                energy = 0.012_dp + 0.04_dp*max(0.0_dp,z)
                if (z > 0) then
                    energy = energy + 1.90_dp*panel(u/z,v/z,-0.21_dp,0.435_dp,0.36_dp,0.207_dp,0.08_dp) + &
                        1.95_dp*panel(u/z,v/z,0.38_dp,0.10_dp,0.22_dp,0.51_dp,0.058_dp) + &
                        1.15_dp*panel(u/z,v/z,0.0_dp,-0.25_dp,0.68_dp,0.22_dp,0.081_dp)
                    energy = energy*(1-0.83_dp*panel(u/z,v/z,0.046_dp,0.13_dp,0.079_dp,0.5_dp,0.065_dp))
                end if
                energy = energy + 1.8_dp*exp(-((y-0.86_dp)/0.07_dp)**2-(z/0.65_dp)**2)
                sky(:,i,j) = real([1.0_dp,0.985_dp,0.975_dp]*energy,real32)
            end do
        end do
    end subroutine studio_reflections

    pure real(dp) function panel(u, v, x, y, half_width, half_height, falloff)
        real(dp), intent(in) :: u, v, x, y, half_width, half_height, falloff
        panel = 0.25_dp*(1+tanh((half_width-abs(u-x))/falloff))*(1+tanh((half_height-abs(v-y))/falloff))
    end function panel

    subroutine place(face, nu, nv, solid, poles)
        type(surface), intent(inout) :: face
        integer, intent(in) :: nu, nv
        logical, intent(in) :: solid
        type(volume) :: body
        real(rk), optional, allocatable, intent(out) :: poles(:,:)
        real(rk) :: stretch(3, 3)
        character(:), allocatable :: blank
        integer :: i

        call check(face%err)
        ! Leave the mesh on A exposed right up to the silhouette.
        if (solid .and. group /= 6) call trace_edges(face, nu-1)
        stretch = 0
        do i = 1, 3
            stretch(i, i) = factor
        end do
        stretch(3,3) = 1
        call face%transform(linear=stretch, offset=origin)
        call check(face%err)
        count = count+1
        if (count >= max_parts) error stop "Increase max_parts."
        last(group) = count
        write(names(count), "(a,1x,i0)") trim(groups(group)),count-last(group-1)
        blank = trim(names(count))//" profile"
        sampling(:, count) = [nu, nv, merge(2, 0, solid)]
        if (solid) then
            call face%transform(offset=[0.0_rk, 0.0_rk, -depth])
            call body%extrude(face, [0.0_rk, 0.0_rk, depth])
            call check(body%err)
            if (present(poles)) poles = body%control_points()
            call design%add_snapshot(blank, body)
        else
            call design%add_snapshot(blank, face)
        end if
        call design%affine(trim(names(count)), blank, matrix, offset, frame_name="Baseline")
        call check(design%err)
    end subroutine place

    ! Drop common seams before sweeping a highlight around each closed outline.
    ! A stroke can meet just part of a longer straight edge, e.g. the stem of F.
    recursive subroutine add_edge(a, b)
        real(rk), intent(in) :: a(2), b(2)
        real(rk) :: t(2), normal(2), c(2), d(2), span
        integer :: i

        span = norm2(b-a)
        if (span < tolerance) return
        t = (b-a)/span
        normal = [-t(2),t(1)]
        do i = 1, n_edges
            c = edges_xy(:,1,i)
            d = edges_xy(:,2,i)
            if (abs(dot_product(normal,c-a)) > tolerance) cycle
            if (abs(dot_product(normal,d-a)) > tolerance) cycle
            if (dot_product(t,d-c) >= 0) cycle
            if (dot_product(t,c-a) <= tolerance .or. dot_product(t,b-d) <= tolerance) cycle
            edges_xy(:,:,i) = edges_xy(:,:,n_edges)
            n_edges = n_edges-1
            call add_edge(a, d)
            call add_edge(c, b)
            return
        end do
        if (n_edges == size(edges_xy,3)) error stop "Too many outline segments"
        n_edges = n_edges+1
        edges_xy(:,1,n_edges) = a
        edges_xy(:,2,n_edges) = b
    end subroutine add_edge

    subroutine trace_edges(face, divisions)
        type(surface), intent(inout) :: face
        integer, intent(in) :: divisions
        integer :: steps
        real(rk) :: t, area
        real(rk), allocatable :: uv(:,:)
        real(rk), allocatable :: xyz(:,:)
        integer :: i

        steps = max(2,divisions)
        allocate(uv(4*steps+1,2))
        do i = 1, steps
            t = real(i-1,rk)/steps
            uv(i,:) = [t, 0.0_rk]
            uv(steps+i,:) = [1.0_rk, t]
            uv(2*steps+i,:) = [1-t, 1.0_rk]
            uv(3*steps+i,:) = [0.0_rk, 1-t]
        end do
        uv(4*steps+1,:) = uv(1,:)
        xyz = face%evaluate(uv)
        call check(face%err)
        area = 0
        do i = 1, 4*steps
            area = area + xyz(i,1)*xyz(i+1,2)-xyz(i,2)*xyz(i+1,1)
        end do
        if (area < 0) xyz = xyz(size(xyz,1):1:-1,:)
        do i = 1, 4*steps, steps
            call trace_side(xyz(i:i+steps,:2))
        end do
    end subroutine trace_edges

    subroutine trace_side(xy)
        real(rk), intent(in) :: xy(:,:)
        integer :: i, n
        real(rk) :: d(2)
        n = size(xy,1)
        d = xy(n,:)-xy(1,:)
        if (maxval(abs((xy(:,1)-xy(1,1))*d(2)-(xy(:,2)-xy(1,2))*d(1))) < tolerance) then
            call add_edge(xy(1,:), xy(n,:))
        else
            do i = 1, n-1
                call add_edge(xy(i,:), xy(i+1,:))
            end do
        end if
    end subroutine trace_side

    subroutine round_edges(radius)
        real(rk), intent(in) :: radius
        real(rk), allocatable :: path(:,:)
        integer :: i, n

        allocate(path(2,n_edges+1))
        do while (n_edges > 0)
            path(:,:2) = edges_xy(:,:,n_edges)
            n_edges = n_edges-1
            n = 2
            do while (norm2(path(:,n)-path(:,1)) > tolerance)
                do i = 1, n_edges
                    if (norm2(path(:,n)-edges_xy(:,1,i)) < tolerance) exit
                end do
                if (i > n_edges) error stop "Open letter contour"
                n = n+1
                path(:,n) = edges_xy(:,2,i)
                edges_xy(:,:,i) = edges_xy(:,:,n_edges)
                n_edges = n_edges-1
            end do
            call rim_surface(path(:,:n), radius)
        end do
    end subroutine round_edges

    ! Rational quarter circles at the front and back, joined by a straight sidewall.
    subroutine rim_surface(path, radius)
        real(rk), intent(in) :: path(:,:), radius
        real(rk), parameter :: v(10) = [0,0,0,1,1,2,2,3,3,3]/3.0_rk
        real(rk), parameter :: out(7) = [0,1,1,1,1,1,0], q = sqrt(0.5_rk)
        real(rk), parameter :: weight(7) = [1.0_rk,q,1.0_rk,1.0_rk,1.0_rk,q,1.0_rk]
        real(rk) :: a(2), b(2), shift(2), z(7)
        real(rk), allocatable :: xyz(:,:,:)
        integer :: i, j, n, first

        n = size(path,2)
        allocate(xyz(n,7,3))
        first = 1
        z = [0.0_rk,0.0_rk,-radius,-depth/2,radius-depth,-depth,-depth]
        do i = 1, n
            a = path(:,i) - path(:,modulo(i-2,n-1)+1)
            b = path(:,modulo(i,n-1)+1) - path(:,i)
            a = a/norm2(a)
            b = b/norm2(b)
            shift = radius*[a(2)+b(2),-a(1)-b(1)]/max(0.16_rk,1+dot_product(a,b))
            do j = 1, 7
                xyz(i,j,:2) = path(:,i)+out(j)*shift
                xyz(i,j,3) = z(j)
            end do
            ! Keep each corner on a patch boundary, including in the interactive viewport.
            if (i <= first) cycle
            if (i == n .or. dot_product(a,b) < 0.97_rk .or. i-first >= 96 .or. &
                norm2(path(:,i)-path(:,modulo(i-2,n-1)+1)) > 55 .or. norm2(path(:,modulo(i,n-1)+1)-path(:,i)) > 55) then
                call rim_patch(xyz(first:i,:,:), v, weight)
                first = i
            end if
        end do
    end subroutine rim_surface

    subroutine rim_patch(xyz, v, weight)
        real(rk), intent(in) :: xyz(:,:,:), v(:), weight(:)
        type(surface) :: rim
        real(rk), allocatable :: u(:), pts(:,:)
        integer :: i, n, m
        real(rk) :: t

        n = size(xyz,1)
        m = n
        ! Straight serifs also follow the curvature of the D face.
        if (group == 7 .and. n == 2) m = 33
        allocate(u(m+2), pts(7*m,3))
        u = [0, (i,i=0,m-1), m-1]/real(m-1,rk)
        if (m == n) then
            pts = reshape(xyz,shape(pts))
        else
            do i = 1, m
                t = real(i-1,rk)/(m-1)
                pts(i::m,:) = (1-t)*xyz(1,:,:) + t*xyz(2,:,:)
            end do
        end if
        if (group == 7) pts(:,3) = pts(:,3) + relief(pts(:,1),pts(:,2))
        call rim%define(knots_u=u, knots_v=v, points=pts, weights=reshape(spread(weight,1,m),[7*m]))
        call place(rim, m, 19, .false.)
    end subroutine rim_patch

    ! Each pair of rails bounds one tensor-product stroke. All dimensions are in font units.
    subroutine stroke(a, b)
        integer, intent(in) :: a(:), b(:)
        type(surface) :: face
        real(rk) :: xyz(size(a), 3)
        integer :: n
        n = size(a)/2
        xyz(:, 1) = [a(1::2), b(1::2)]
        xyz(:, 2) = [a(2::2), b(2::2)]
        xyz(:, 3) = 0
        call face%define(counts=[n, 2], points=xyz)
        call place(face, merge(2, 29, n == 2), 2, .true.)
    end subroutine stroke

    subroutine block_face(x1, y1, x2, y2)
        integer, intent(in) :: x1, y1, x2, y2
        call stroke([x1, y1, x2, y1], [x1, y2, x2, y2])
    end subroutine block_face

    ! All six letters use the Clarendon BT outlines in the same design units.
    subroutine letter_f()
        call block_face(0, 0, 737, 156)
        call stroke([80, 156, 171, 156, 193, 177], [641, 156, 549, 156, 526, 178])
        call stroke([193, 177, 215, 199, 215, 283], [526, 178, 504, 200, 504, 283])
        call block_face(215, 283, 504, 1092)
        call stroke([215, 1092, 215, 1176, 193, 1197], [504, 1092, 504, 1145, 504, 1197])
        call stroke([193, 1197, 171, 1219, 80, 1219], [504, 1197, 504, 1208, 504, 1219])
        call block_face(0, 1219, 1278, 1374)
        call stroke([760, 1219, 897, 1219, 965, 1195], [1278, 1219, 1278, 1207, 1278, 1195])
        call stroke([965, 1195, 1033, 1171, 1063, 1116], [1278, 1195, 1278, 1155, 1278, 1116])
        call stroke([1063, 1116, 1092, 1063, 1106, 987], [1278, 1116, 1278, 1051, 1278, 987])
        call stroke([1106, 987, 1120, 912, 1120, 805], [1278, 987, 1278, 896, 1278, 805])
        call stroke([504, 639, 541, 639], [504, 797, 539, 797])
        call stroke([541, 639, 668, 639, 708, 587], [539, 797, 668, 797, 708, 841])
        call stroke([708, 587, 749, 536, 758, 359], [708, 841, 748, 886, 758, 1046])
        call stroke([758, 359, 914, 358], [758, 1046, 914, 1047])
    end subroutine letter_f

    subroutine letter_o()
        integer, parameter :: outer(2, 17) = reshape([0, 483, 0, 719, 149, 861, 298, 1004, 545, 1004, 793, 1004, &
            942, 861, 1092, 718, 1092, 483, 1092, 249, 942, 107, 793, -35, 545, -35, 298, -35, 149, 107, 0, 249, 0, 483], [2, 17])
        integer, parameter :: inner(2, 17) = reshape([279, 483, 279, 671, 345, 764, 412, 858, 545, 858, 679, 858, &
            746, 764, 813, 671, 813, 483, 813, 297, 746, 204, 679, 111, 545, 111, 411, 111, 345, 203, 279, 296, 279, 483], [2, 17])
        integer :: i
        do i = 1, 15, 2
            call stroke(reshape(outer(:, i:i+2), [6]), reshape(inner(:, i:i+2), [6]))
        end do
    end subroutine letter_o

    subroutine letter_r()
        call block_face(0, 0, 651, 137)
        call stroke([68, 137, 138, 137, 161, 159], [549, 137, 479, 137, 455, 159])
        call stroke([161, 159, 184, 181, 184, 260], [455, 159, 432, 181, 432, 260])
        call block_face(184, 260, 432, 707)
        call stroke([184, 707, 184, 786, 161, 807], [432, 707, 432, 757, 432, 807])
        call stroke([161, 807, 138, 829, 68, 829], [432, 807, 432, 818, 432, 829])
        call block_face(0, 829, 432, 967)
        call stroke([432, 821, 480, 907, 544, 950], [432, 520, 432, 680, 500, 782])
        call stroke([544, 950, 608, 993, 688, 993], [500, 782, 568, 885, 670, 885])
        call stroke([688, 993, 798, 993, 867, 931], [670, 885, 688, 885, 709, 879])
        call stroke([867, 931, 936, 870, 936, 772], [709, 879, 731, 874, 754, 864])
        call stroke([936, 772, 936, 695, 890, 646], [754, 864, 693, 847, 661, 811])
        call stroke([890, 646, 844, 598, 770, 598], [661, 811, 629, 776, 629, 725])
        call stroke([770, 598, 707, 598, 668, 633], [629, 725, 629, 669, 668, 633])
    end subroutine letter_r

    ! Bisect a quadratic Bezier span without changing its shape.
    pure function bisect(p) result(q)
        real(rk), intent(in) :: p(2, 3)
        real(rk) :: q(2, 5)
        q(:, 1) = p(:, 1)
        q(:, 2) = (p(:, 1)+p(:, 2))/2
        q(:, 4) = (p(:, 2)+p(:, 3))/2
        q(:, 3) = (q(:, 2)+q(:, 4))/2
        q(:, 5) = p(:, 3)
    end function bisect

    subroutine letter_c()
        ! Pair the outside and inside outlines from the lower lip to the top bracket.
        real(rk), parameter :: outside(2, 25) = reshape([1350,532, 1330,258, 1181,108, 1033,-41, 780,-41, &
            629,-41, 507,6, 385,53, 289,150, 183,255, 128,392, 74,530, 74,688, 74,847, 127,979, 180,1112, &
            287,1219, 384,1316, 504,1365, 624,1415, 762,1415, 872,1415, 969,1380, 1067,1346, 1161,1274], [2,25])
        real(rk), parameter :: inside(2, 15) = reshape([1174,532, 1144,344, 1050,245, 956,147, 805,147, &
            611,147, 504,285, 397,424, 397,678, 397,945, 504,1096, 612,1247, 801,1247, 963,1247, 1065,1139], [2,15])
        real(rk) :: inner(2,25), net(3,128)
        logical :: edges(128,128)
        integer :: i, j, n

        n = 0
        edges = .false.

        inner(:,1:5) = inside(:,1:5)
        do i = 0, 4
            inner(:,5+i*4:9+i*4) = bisect(inside(:,5+i*2:7+i*2))
        end do
        do i = 1, 23, 2
            call c_span(outside(:,i:i+2), inner(:,i:i+2), net, edges, n)
        end do

        ! Turn the stroke down into the square terminal. Its raised serif shares the top edge.
        call c_span(reshape([1161,1274, 1350,1274]*1.0_rk,[2,2]), reshape([1065,1139, 1350,1139]*1.0_rk,[2,2]), net, edges, n)
        call c_span(reshape([1161,1274, 1350,1274]*1.0_rk,[2,2]), reshape([1202,1397, 1350,1397]*1.0_rk,[2,2]), net, edges, n)
        call c_span(reshape([1350.0_rk,1139.0_rk, 1350.0_rk,986.5_rk, 1350.0_rk,834.0_rk],[2,3]), &
            reshape([1065,1139, 1168,1031, 1192,834]*1.0_rk,[2,3]), net, edges, n)

        ! Each shared pole and rail appears once. Positions come from the extruded control lattice.
        print "(a,i0)", "C control points ", n
        call round_edges(6.0_rk)
        origin = 0
        group = 5
        do i = 1, n
            call marker(net(:,i))
            do j = 1, i-1
                if (edges(j,i)) call rail(net(:,j), net(:,i))
            end do
        end do
    end subroutine letter_c

    subroutine c_span(outer, inner, net, edges, total)
        real(rk), intent(in) :: outer(:,:), inner(:,:)
        real(rk), intent(inout) :: net(:,:)
        logical, intent(inout) :: edges(:,:)
        integer, intent(inout) :: total
        real(rk), allocatable :: poles(:,:)
        type(surface) :: face
        real(rk) :: xyz(2*size(outer,2),3)
        integer :: n, i, j, axis, step, a, b, counts(3), ids(4*size(outer,2))

        n = size(outer,2)
        counts = [n,2,2]
        xyz(:n,:2) = transpose(outer)
        xyz(n+1:,:2) = transpose(inner)
        xyz(:,3) = 0
        call face%define(counts=[n,2], points=xyz)
        call place(face, merge(2,41,n == 2), 2, .true., poles)
        do i = 1, size(poles,1)
            do j = 1, total
                if (maxval(abs(net(:,j)-poles(i,:))) < 1e-8_rk) exit
            end do
            if (j > total) then
                if (j > size(net,2)) error stop "Control lattice overflow"
                total = j
                net(:,j) = poles(i,:)
            end if
            ids(i) = j
            step = 1
            do axis = 1, 3
                if (mod((i-1)/step,counts(axis)) > 0) then
                    a = ids(i-step)
                    b = ids(i)
                    edges(min(a,b),max(a,b)) = .true.
                end if
                step = step*counts(axis)
            end do
        end do
    end subroutine c_span

    subroutine marker(p)
        real(rk), intent(in) :: p(3)
        type(surface) :: face
        type(curve) :: meridian

        call meridian%half_circle(p, marker_radius)
        call face%revolve(meridian, pivot=p, axis=[1.0_rk, 0.0_rk, 0.0_rk], angle=2*pi)
        call place(face, 17, 33, .false.)
        net_finish(count) = merge(1, 3, p(3) >= 0)
    end subroutine marker

    subroutine rail(a, b)
        real(rk), intent(in) :: a(3), b(3)
        type(frame_t) :: section
        type(surface) :: face
        type(curve) :: ring
        real(rk) :: d(3)

        d = b-a
        call section%from_normal(a, d, ok)
        if (.not. ok) error stop "Invalid control rail"
        call ring%circle([0.0_rk, 0.0_rk, 0.0_rk], rail_radius, frame=section)
        call face%extrude(ring, d)
        call place(face, 13, 2, .false.)
        net_finish(count) = merge(2, 3, min(a(3),b(3)) >= 0)
    end subroutine rail

    subroutine letter_a()
        ! Each leg has three foot blocks, a curved transition and three straight bands.
        real(rk), parameter :: levels(4) = [438,600,1075,1374]
        real(rk), parameter :: left(4) = [469,526,692,724], right(4) = [922,866,692,724]
        ! Mirror the outside rails so target-size meshing gives both legs the same row count.
        real(rk), parameter :: slope = 400.0_rk/1085, outside(4) = 180 + (levels-289)*slope
        real(rk) :: edges(2,4)
        integer :: i, side, base, joint

        do side = 1, 2
            base = (side-1)*7
            joint = (side-1)*6
            if (side == 1) then
                edges(1,:) = outside
                edges(2,:) = left
                call foot([-29,119,418,610], edges(:,1), slope)
            else
                edges(1,:) = right
                edges(2,:) = 1448-outside
                call foot([774,973,1329,1485], edges(:,1), -slope)
            end if
            do i = 1, 3
                call leg(edges(:,i), edges(:,i+1), levels(i:i+1))
            end do
            do i = 1, 2
                call joints(joint+i)%define(base+i, 2, base+i+1, 1)
            end do
            call joints(joint+3)%define(base+2, 4, base+4, 3)
            do i = 4, 6
                call joints(joint+i)%define(base+i, 4, base+i+1, 3)
            end do
        end do
        call leg([left(1),right(1)], [left(2),right(2)], levels(:2))
        call joints(13)%define(7, 2, 14, 1)
        call joints(14)%define(5, 2, 15, 1)
        call joints(15)%define(12, 1, 15, 2)
    end subroutine letter_a

    ! Both sides of the curved shoulder use the same heights and knots.
    ! The transverse mesh lines therefore stay horizontal at any pitch.
    subroutine foot(x, top, slope)
        integer, intent(in) :: x(4)
        real(rk), intent(in) :: top(2), slope
        real(rk), parameter :: u(4) = [0,0,1,1]
        real(rk), parameter :: v(8) = [0.0_rk,0.0_rk,0.0_rk,0.28_rk,0.28_rk,1.0_rk,1.0_rk,1.0_rk]
        real(rk), parameter :: y(5) = [156.0_rk,176.0_rk,235.0_rk,336.5_rk,438.0_rk]
        real(rk) :: xyz(10,3)
        type(surface) :: face
        integer :: i

        do i = 1, 3
            call block_face(x(i),0,x(i+1),156)
        end do
        ! Start at the central foot block and blend into the straight leg on its tangent.
        xyz(1:2,1) = x(2:3)
        do i = 2, 5
            xyz(2*i-1:2*i,1) = top + slope*(y(i)-y(5))
        end do
        xyz(1::2,2) = y
        xyz(2::2,2) = y
        xyz(:,3) = 0
        call face%define(knots_u=u, knots_v=v, points=xyz)
        call place(face, 2, 101, .true.)
    end subroutine foot

    subroutine leg(bottom, top, y)
        real(rk), intent(in) :: bottom(2), top(2), y(2)
        type(surface) :: face
        real(rk) :: xyz(4,3)

        xyz(:,1) = [bottom,top]
        xyz(:,2) = [y(1),y(1),y(2),y(2)]
        xyz(:,3) = 0
        call face%define(counts=[2,2], points=xyz)
        call place(face, 2, 2, .true.)
    end subroutine leg

    subroutine letter_d()
        ! The bowl, vertical stem and slab serifs share one continuous reflective crown.
        real(rk), parameter :: outside(2,9) = reshape([827,1374, 1187,1374, 1371,1200, 1556,1026, &
            1556,688, 1556,350, 1371,175, 1186,0, 827,0], [2,9])
        real(rk), parameter :: inside(2,17) = reshape([731,1219, 892,1219, 972,1193, 1052,1168, 1110,1108, &
            1168,1048, 1201,937, 1235,826, 1235,688, 1235,550, 1201,438, 1168,326, 1110,266, &
            1052,206, 972,181, 892,156, 731,156], [2,17])
        real(rk), parameter :: stem(2,11) = reshape([127,156, 218,156, 240,177, 262,199, 262,283, &
            262,687, 262,1092, 262,1176, 240,1197, 218,1219, 127,1219], [2,11])
        real(rk) :: rim(2,17), edge(2,3)
        integer :: i

        do i = 0, 3
            rim(:,4*i+1:4*i+5) = bisect(outside(:,2*i+1:2*i+3))
        end do
        do i = 1, 15, 2
            call polish(rim(:,i:i+2), inside(:,i:i+2), .true.)
        end do
        do i = 1, 9, 2
            edge(1,:) = 551
            edge(2,:) = [stem(2,i), (stem(2,i)+stem(2,i+2))/2, stem(2,i+2)]
            call polish(stem(:,i:i+2), edge, .true.)
        end do
        call slab(0,156)
        call slab(1374,1219)
    end subroutine letter_d

    subroutine slab(y, inner)
        integer, intent(in) :: y, inner
        real(rk), parameter :: lower(4) = [47,127,551,731], upper(4) = [47,127,551,827]
        real(rk) :: a(2,3), b(2,3)
        integer :: i
        type(surface) :: face

        do i = 1, 3
            a(1,:) = [upper(i), (upper(i)+upper(i+1))/2, upper(i+1)]
            b(1,:) = [lower(i), (lower(i)+lower(i+1))/2, lower(i+1)]
            a(2,:) = y
            b(2,:) = inner
            call polish(a, b, i /= 2)
        end do
        call face%define(counts=[2,2], points=reshape([real(rk) :: 47,47,47,47,y,inner,y,inner,0,0,-depth,-depth],[4,3]))
        call crown(face)
        call place(face, 17, 2, .false.)
    end subroutine slab

    subroutine polish(a, b, inner_wall)
        real(rk), intent(in) :: a(2,3), b(2,3)
        logical, intent(in) :: inner_wall
        type(surface) :: face
        real(rk) :: xyz(6,3)
        integer :: j

        xyz(:3,:2) = transpose(a)
        xyz(4:,:2) = transpose(b)
        do j = 0, 1
            xyz(:,3) = -depth*j
            call face%define(counts=[3,2], points=xyz)
            if (j == 0) call trace_edges(face, 64)
            call crown(face)
            call place(face, 65, 17, .false.)
        end do
        xyz(:3,3) = 0
        xyz(4:,3) = -depth
        do j = 1, 2
            if (j == 2 .and. .not. inner_wall) cycle
            xyz(:3,:2) = transpose(merge(a,b,j == 1))
            xyz(4:,:2) = xyz(:3,:2)
            call face%define(counts=[3,2], points=xyz)
            call crown(face)
            call place(face, 65, 2, .false.)
        end do
    end subroutine polish

    elemental real(rk) function relief(x,y)
        real(rk), intent(in) :: x,y
        relief = -0.000067_rk*(y-687)**2 - 0.000093_rk*(x-801)**2
    end function relief

    subroutine crown(face)
        use forcad_core, only: grid
        type(surface), intent(inout) :: face
        real(rk), parameter :: u(5) = [0.0_rk, 0.25_rk, 0.5_rk, 0.75_rk, 1.0_rk]
        real(rk), allocatable :: uv(:,:), xy(:,:)
        call grid%ndgrid(u, u, uv)
        xy = face%evaluate(uv)
        xy(:, 3) = xy(:, 3) + relief(xy(:,1),xy(:,2))
        call face%define(counts=[5, 5], points=xy)
        call face%fit_bspline(uv, xy, [5, 5])
        if (.not. face%err%ok) error stop face%err%get_message()
    end subroutine crown
end program forcad_logo
