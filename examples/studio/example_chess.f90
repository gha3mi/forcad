!> A double king-pawn opening on a brass-edged board. Each family shares one turned profile.
program example_chess
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use forcad_core, only: diagnostic, rk, model, surface_t => surface, volume_t => volume, connection_t => connection, &
        frame_t => frame
    use forcad_render, only: material, light_t => light
    use forcad_studio, only: application, document_t => document, target, selection_t => selection
    implicit none(type, external)

    ! All lengths are in millimetres.
    real(rk), parameter :: pi = acos(-1.0_rk), z_axis(3) = [0, 0, 1]
    real(rk), parameter :: pitch = 50, half = 4*pitch
    real(rk), parameter :: tongue = 6.0_rk, groove = tongue+0.25_rk
    real(rk), parameter :: felt = 0.8_rk, sole = 3.0_rk
    character(*), parameter :: files = "abcdefgh", ranks = "12345678"
    character(6), parameter :: family(*) = [character(6) :: "Rook", "Knight", "Bishop", "Queen", "King", "Pawn"]
    integer, parameter :: back(8) = [1, 2, 3, 4, 5, 3, 2, 1]

    character(*), parameter :: output = "build/chess.fcad"
    real(dp), parameter :: camera_eye(3) = [0.58_dp, -1.0_dp, 0.78_dp], vertical(3) = [0, 0, 1]
    type(application) :: studio
    type(document_t), pointer :: project
    type(document_t), target :: saved
    logical :: exists

    inquire (file=output, exist=exists)
    if (exists) error stop "Move the existing " // output // " before regenerating it."
    call studio%initialize()
    call check(studio%err)
    call studio%new_project()
    call check(studio%err)
    project => studio%document()
    if (.not. associated(project)) error stop studio%err%get_message()
    call project%set_units(model="mm")
    call check(project%err)

    call build_chess()

    call project%set_light("Soft key", light_t(direction=[0.6_dp, 0.4_dp, -1.0_dp], intensity=0.46_dp, &
        color=[1.0_dp, 0.92_dp, 0.80_dp], shadows=.true.))
    call check(project%err)
    call project%set_light("Cool rim", light_t(direction=[-0.8_dp, -0.7_dp, -0.6_dp], intensity=0.34_dp, &
        color=[0.72_dp, 0.87_dp, 1.0_dp]))
    call check(project%err)
    call studio%refresh()
    call check(studio%err)
    associate (view => studio%view)
        call view%set_layers(geometry=.true., meshes=.false., render=.false.)
        call check(view%err)
        call view%set_guides(grid=.false., edges=.false.)
        call check(view%err)
        call view%set_camera(eye=camera_eye, target=[0.0_dp, 0.0_dp, 0.0_dp], up=vertical)
        call check(view%err)
        call view%fit(around_panels=.false.)
        call check(view%err)
    end associate

    call project%save(output)
    call check(project%err)
    nullify(project)
    call studio%close()
    call check(studio%err)

    ! Check the mesh stored in the file that the user will open.
    call saved%open(output)
    call check(saved%err)
    print "(a,i0,a,i0,a,i0,a)", "Saved " // output // ". Surfaces ", saved%count(2), ", solids ", saved%count(3), &
        ", meshes ", saved%mesh_count(), "."
    if (saved%mesh_count() == 0) error stop "Missing conforming mesh"
    call verify_meshes(saved)

contains

    subroutine build_chess()
        call board()
        call pieces()
    end subroutine build_chess

    function square(file, rank) result(label)
        integer, intent(in) :: file, rank
        character(2) :: label

        label = files(file:file) // ranks(rank:rank)
    end function square

    subroutine board()
        type(selection_t) :: tiles, pale, dark
        type(connection_t) :: joints(112)
        type(target) :: tile
        real(rk) :: corner(3)
        integer :: i, j, k, n

        n = 0
        do j = 1, 8
            do i = 1, 8
                k = i + 8*(j-1)
                corner = [pitch*(i-1)-half, pitch*(j-1)-half, -8.0_rk]
                call tile_block(corner, square(i,j), tile)
                call tiles%add(tile)
                if (mod(i+j, 2) == 0) then
                    call dark%add(tile)
                else
                    call pale%add(tile)
                end if
                if (i > 1) then
                    n = n+1
                    call joints(n)%define(k-1, 2, k, 1)
                end if
                if (j > 1) then
                    n = n+1
                    call joints(n)%define(k-8, 4, k, 3)
                end if
            end do
        end do
        call project%set_material(dark, material(rgb=[52,101,99], roughness=0.36_dp), "Verdigris")
        call check(project%err)
        call project%set_material(pale, material(rgb=[225,203,160], roughness=0.39_dp), "Maple")
        call check(project%err)
        call project%set_texture("Maple", field="0.93+0.07*noise(4*u,48*v)", pixels=128)
        call check(project%err)
        call group(tiles, "Playing field", joints, [5,5,1])

        call foundation()
    end subroutine board

    subroutine tile_block(corner, label, tile)
        real(rk), intent(in) :: corner(3)
        character(*), intent(in) :: label
        type(target), intent(out) :: tile
        type(frame_t) :: placement
        type(volume_t) :: body

        placement%origin = corner
        call body%box([pitch,pitch,8.0_rk], [2,2,2], frame=placement)
        call project%add(body, tile, "Square "//label)
        call check(project%err)
    end subroutine tile_block

    ! The middle ply projects 6 mm into the rails. The groove has 0.25 mm
    ! of root clearance, while both shoulders bear against the plywood faces.
    subroutine foundation()
        type(selection_t) :: core, feet
        type(volume_t) :: foot
        type(target) :: item
        real(rk), parameter :: span(3) = [half,half+tongue,half], z(4) = [-21,-17,-13,-8]
        real(rk) :: r, corner(3), sizes(3)
        integer :: i, j, k

        do i = 1, 3
            r = span(i)
            corner = [-r,-r,z(i)]
            sizes = [2*r,2*r,z(i+1)-z(i)]
            if (i==1) then
                call beam(corner, sizes, "Backing ply", "Birch ply", material(rgb=[184,133,81],roughness=0.58_dp), item)
            else
                call beam(corner, sizes, merge("Core tongue","Facing ply ",i==2), "Birch ply", item=item)
            end if
            call core%add(item)
        end do
        call group(core, "Tongued substrate")

        ! Cross sections are half-widths measured from the playing field edge.
        ! A narrow brass band fits the groove layer outside the hardwood web.
        call rails("Lower shoulder", 0.0_rk, [17,19,19], [-21,-19,-17], "Rosewood", &
            material(rgb=[98,51,35], roughness=0.36_dp))
        call project%set_texture("Rosewood", field="0.74+0.26*noise(5*u,96*v)", pixels=256)
        call check(project%err)
        call rails("Groove web", groove, [17,17], [-17,-13], "Rosewood")
        call rails("Brass reveal", 17.0_rk, [19,19], [-17,-13], "Brass", &
            material(rgb=[225,162,70], metallic=0.68_dp, roughness=0.28_dp))
        call rails("Upper shoulder", 0.0_rk, [19,19], [-13,-8], "Rosewood")
        call rails("Field border", 0.0_rk, [2,2], [-8,0], "Brass")
        call rails("Rounded cap", 2.0_rk, [19,19,19,16], [-8,-3,-1,0], "Rosewood")

        ! Each support is fully under the back ply and recessed from the edge.
        k = 0
        do j = -1, 1, 2
            do i = -1, 1, 2
                k = k+1
                r = half-24
                call foot%ring([i*r,j*r,z(1)-4], 15.0_rk, 4.0_rk, 4.0_rk)
                if (k==1) then
                    call part(foot, "Foot 1", "Cork rubber", material(rgb=[61,49,39], roughness=0.9_dp), item)
                else
                    call part(foot, numbered("Foot",k), "Cork rubber", item=item)
                end if
                call feet%add(item)
            end do
        end do
        call group(feet, "Non-slip feet")
    end subroutine foundation

    ! At every height, each rail extends exactly to the two 45 degree mitres.
    ! U follows the grain, V runs outwards and W follows the moulding profile.
    subroutine rails(label, inset, outside, levels, finish, value)
        character(*), intent(in) :: label, finish
        real(rk), intent(in) :: inset
        integer, intent(in) :: outside(:), levels(:)
        type(material), optional, intent(in) :: value
        type(selection_t) :: members
        type(connection_t) :: joints(4)
        type(target) :: strip
        type(volume_t) :: rail
        real(rk) :: x(2), y(2), net(2,2,size(levels),3), r
        real(rk) :: first(2,size(levels),3), previous(2,size(levels),3)
        integer :: i, j, k

        if (minval(outside)<=inset) error stop "No wood left behind frame groove"
        do i = 1, 4
            x = anint([cos((i-1)*pi/2),sin((i-1)*pi/2)])
            y = [-x(2),x(1)]
            do k = 1, size(levels)
                do j = 1, 2
                    r = half+merge(inset,real(outside(k),rk),j==1)
                    net(1,j,k,:) = [r*(y-x),real(levels(k),rk)]
                    net(2,j,k,:) = [r*(y+x),real(levels(k),rk)]
                end do
            end do
            ! Equal control nets give an exact joint along the full moulding.
            if (i==1) then
                first = net(2,:,:,:)
            else if (maxval(abs(previous-net(2,:,:,:)))>1.0e-8_rk) then
                error stop "Open frame mitre"
            end if
            previous = net(1,:,:,:)
            call rail%define(counts=[2,2,size(levels)], points=reshape(net,[4*size(levels),3]))
            if (i==1) then
                call part(rail, numbered(label,i), finish, value, strip)
            else
                call part(rail, numbered(label,i), finish, item=strip)
            end if
            call members%add(strip)
            call joints(i)%define(i, 1, mod(i,4)+1, 2)
        end do
        if (maxval(abs(previous-first))>1.0e-8_rk) error stop "Frame does not close"
        call group(members, label, joints)
    end subroutine rails

    ! The central square and four exact rational quadrants avoid a pole along the axis.
    ! W follows the lathe profile. The outer blocks run radially in U and counterclockwise in V.
    subroutine turned(body, radii, levels)
        type(volume_t), intent(out) :: body(5)
        real(rk), intent(in) :: radii(:), levels(:)
        real(rk), parameter :: c = sqrt(0.5_rk), inner = 0.41_rk, w(3) = [1.0_rk,c,1.0_rk]
        real(rk), parameter :: s(3) = [-1,0,1], outer(3) = [c,2*c,c]
        real(rk) :: points(9*size(radii),3), weights(9*size(radii)), x(2), y(2), p(2)
        integer :: i, j, k, q, n, rows

        ! A positive-weight spline stays inside its meridian control envelope.
        if (2*maxval(radii)>=pitch) error stop "Turned profile crosses a square edge"
        if (any(levels(2:)<=levels(:size(levels)-1))) error stop "Fold in turning profile"
        do q = 0, 4
            rows = merge(3, 2, q == 0)
            ! Exact quarter-turns keep common corners identical even after placement.
            x = anint([cos((q-1)*pi/2), sin((q-1)*pi/2)])
            y = [-x(2), x(1)]
            n = 0
            do k = 1, size(radii)
                do j = 1, 3
                    do i = 1, rows
                        n = n+1
                        weights(n) = w(j)
                        if (q == 0) then
                            p = inner*[s(i),s(j)]
                            weights(n) = weights(n)*w(i)
                        else if (i == 1) then
                            p = inner*(x+s(j)*y)
                        else
                            p = outer(j)*x + c*s(j)*y
                        end if
                        points(n,:) = [p*radii(k),levels(k)]
                    end do
                end do
            end do
            call body(q+1)%define(degree=[rows-1,2,2], counts=[rows,3,size(radii)], points=points(:n,:), weights=weights(:n))
            if (.not. body(q+1)%err%ok) error stop body(q+1)%err%get_message()
        end do
    end subroutine turned

    subroutine pieces()
        type(model) :: design
        type(volume_t) :: blocks(13), collar
        type(connection_t) :: joins(8), contact(1)
        type(selection_t) :: all_parts, armies(2), trim_parts, piece, pads, foot
        type(target) :: item
        integer, parameter :: sides(4) = [2,4,1,3]
        character(5), parameter :: heights(6) = ["55 mm","64 mm","70 mm","83 mm","94 mm","46 mm"]
        integer :: rook_cells(3,11)
        logical :: occupied(8,8)
        type(frame_t) :: board_frame
        integer :: i, j, rank, f, side, n, counts(6), start(32), last(32), k, offset, ends(6)
        character(32) :: names(32*(size(blocks)+2)), labels(32), base, master
        character(48) :: factors(3)
        character(:), allocatable :: kind
        real(rk) :: origin(3), edge(3), r, bore

        call contact(1)%define(1, 6, 2, 5)

        do i = 1, 4
            call joins(i)%define(1, sides(i), i+1, 1, flip=[i==2.or.i==3,.false.])
            call joins(i+4)%define(i+1, 4, mod(i,4)+2, 3)
        end do

        ! Author the six masters once. Each visible instance keeps its dependency on its own family height.
        do f = 1, size(family)
            kind = trim(family(f))
            call prototype(f, blocks, counts(f), ends(f))
            call design%set_parameter(kind//"Height", heights(f))
            ! Family heights include both the fixed brass collar and the felt.
            ! A height edit scales only the turned stock above this datum.
            edge = blocks(2)%evaluate([1.0_rk,0.5_rk,0.0_rk])
            r = edge(1)-0.5_rk
            bore = 0.32_rk*r
            call collar%ring(0*z_axis, r, bore, felt)
            call design%add_snapshot(kind//" pad", collar)
            call collar%ring(felt*z_axis, r, bore, sole-felt)
            call design%add_snapshot(kind//" weight", collar)
            factors = "1"
            write (factors(3),"(3a,f0.2,3a)") "(",kind,"Height - ",sole," mm) / (",heights(f),")"
            do j = 1, counts(f)
                base = numbered(kind//" blank",j)
                master = numbered(kind//" master",j)
                call design%add_snapshot(base, blocks(j))
                call design%scale(master, base, factors)
                if (f == 2) call design%rotate(numbered("Reversed knight",j), master, z_axis, pi)
            end do
            if (.not. design%err%ok) error stop design%message()
        end do

        ! Both knights turn about their local Z. Placement always uses the board axes.
        call design%set_frame("Board", board_frame)
        occupied = .false.
        n = 0
        do k = 1, 32
            side = 1 + (k-1)/16
            i = 1 + mod(k-1,8)
            f = merge(back(i), 6, mod(k-1,16) < 8)
            rank = merge(1,2,f/=6)
            if (i == 5 .and. f == 6) rank = 4
            if (side == 2) rank = 9-rank
            if (occupied(i,rank)) error stop "Two chessmen occupy the same square"
            occupied(i,rank) = .true.
            kind = trim(family(f))
            labels(k) = merge("White ","Black ",side==1)//kind//" "//square(i, rank)
            origin = [i-4.5_rk, rank-4.5_rk, 0.0_rk]*pitch
            start(k) = n+1
            do j = 1, counts(f)
                n = n+1
                master = numbered(kind//" master",j)
                if (side == 2 .and. f == 2) master = numbered("Reversed knight",j)
                names(n) = numbered(trim(labels(k)), j)
                call design%move(names(n), master, origin+sole*z_axis, frame_name="Board")
            end do
            last(k) = n
            names(n+1) = trim(labels(k))//" felt"
            names(n+2) = trim(labels(k))//" collar"
            call design%move(names(n+1), kind//" pad", origin, frame_name="Board")
            call design%move(names(n+2), kind//" weight", origin, frame_name="Board")
            n = n+2
        end do
        call project%add(design, names(:n), all_parts)
        call check(project%err)
        do k = 1, 32
            side = 1 + (k-1)/16
            f = merge(back(1+mod(k-1,8)), 6, mod(k-1,16)<8)
            call piece%clear()
            do i = start(k), last(k)
                item = all_parts%at(i)
                call piece%add(item)
                offset = i-start(k)+1
                if (offset > ends(f)) then
                    call trim_parts%add(item)
                else
                    call armies(side)%add(item)
                end if
            end do
            ! The annular sole is a separate bonded assembly. Its central relief
            ! keeps the board contact on a flat felt ring around the outside.
            call foot%clear()
            call foot%add(all_parts%at(last(k)+1))
            call foot%add(all_parts%at(last(k)+2))
            call pads%add(foot%at(1))
            call trim_parts%add(foot%at(2))
            call project%probe(piece%at(1),[0.5_rk,0.5_rk,0.0_rk],edge)
            call check(project%err)
            if (abs(edge(3)-sole)>1.0e-7_rk) error stop "Chessman does not sit on its collar"
            call group(foot, trim(labels(k))//" sole", contact)
            if (f == 1) then
                ! Use fewer cells through the short crenellations than along the tower.
                rook_cells(:,:5) = spread([5,5,20],2,5)
                rook_cells(:,6:) = spread([3,3,4],2,6)
                call group(piece, trim(labels(k)), joins, patch_cells=rook_cells)
            else
                call group(piece, trim(labels(k)), joins)
            end if
        end do
        call project%set_material(armies(1), material(rgb=[255,235,195], clearcoat=0.36_dp), "Porcelain")
        call check(project%err)
        call project%set_material(armies(2), material(rgb=[53,75,105], clearcoat=0.58_dp), "Midnight lacquer")
        call check(project%err)
        call project%set_material(pads, material(rgb=[32,65,58],roughness=0.92_dp), "Wool felt")
        call check(project%err)
        call project%assign_material(trim_parts, "Brass")
        call check(project%err)
    end subroutine pieces

    ! Each meridian has a rolled foot, tapered stem and a distinctive crown.
    subroutine prototype(f, blocks, count, plain)
        integer, intent(in) :: f
        type(volume_t), intent(out) :: blocks(:)
        integer, intent(out) :: count, plain
        type(surface_t) :: meridian
        type(frame_t) :: placement
        integer :: i
        real(rk) :: p(4,3), angle
        real(rk), allocatable :: controls(:,:)

        count = 5
        select case (f)
        case (1)
            call turned(blocks(:5), real([16,19,19,16,16,13,11,11,12,16,16,15],rk), &
                real([0,2,6,7,10,12,20,36,39,41,46,48],rk))
            p(:,1) = [10,15,10,15]
            p(:,2) = 0
            p(:,3) = [48,48,55,55]
            call meridian%define(counts=[2,2], points=p)
            do i = 1, 6
                call blocks(5+i)%revolve(meridian, pivot=0*z_axis, axis=z_axis, angle=-pi/5)
                call blocks(5+i)%transform(angles=[0.0_rk,0.0_rk,pi*i/3])
            end do
            count = 11
        case (2)
            call turned(blocks(:5), real([15,18,18,15,15,12,14,14,12],rk), real([0,2,6,7,10,13,14,17,18],rk))
            call horse(blocks(6:9))
            count = 9
        case (3)
            call turned(blocks(:5), real([15,18,18,15,15,9,6,6,12,12,7,11,10,4,2,4,3,1],rk), &
                real([0,2,6,7,10,14,27,36,38,42,44,48,56,61,63,65,69,70],rk))
        case (4)
            call turned(blocks(:5), real([17,20,20,17,17,10,7,7,13,13,8,11,16,10,5,3,6,4,1],rk), &
                real([0,2,7,8,12,17,34,48,50,54,57,65,72,73,74,75,78,82,83],rk))
            do i = 1, 7
                angle = 2*pi*i/7
                call blocks(5+i)%ring([13*cos(angle),13*sin(angle),70.0_rk], 1.65_rk, 0.1_rk, 5.0_rk)
            end do
            count = 12
        case (5)
            call turned(blocks(:5), real([18,21,21,18,18,11,7,7,14,14,9,12,14,13,6,6],rk), &
                real([0,2,7,8,12,17,34,52,54,58,61,65,71,76,78,80],rk))
            placement%origin = [-2.0_rk,-2.0_rk,80.0_rk]
            call blocks(6)%box([4.0_rk,4.0_rk,14.0_rk], [2,2,2], frame=placement)
            do i = 1, 2
                placement%origin = [real(11*i-20,rk),-2.0_rk,86.0_rk]
                call blocks(6+i)%box([7.0_rk,4.0_rk,4.0_rk], [2,2,2], frame=placement)
            end do
            count = 8
        case default
            call turned(blocks(:5), real([12,15,15,12,12,8,5,5,9,9,5,10,10,6,1],rk), &
                real([0,2,5,6,8,11,18,22,23,26,27,31,40,45,46],rk))
        end select
        plain = merge(5, count, f == 4 .or. f == 5)
        do i = 6, count
            if (.not.blocks(i)%err%ok) error stop blocks(i)%err%get_message()
            controls = blocks(i)%control_points()
            if (2*maxval(abs(controls(:,1:2)))>=pitch) error stop "Crown crosses a square edge"
        end do
    end subroutine prototype

    ! Shaped sections bend forward from the neck into the muzzle. Both ears taper towards the poll.
    subroutine horse(blocks)
        type(volume_t), intent(out) :: blocks(4)
        real(rk), parameter :: y(7) = [0,-5,-9,-8,-4,4,11], z(7) = [18,29,43,56,58,52,46]
        real(rk), parameter :: width(7) = [10,8,7,6,7,6,4], depth(7) = [11,9,8,8,9,7,5]
        real(rk) :: p(63,3), theta, section(3), tip(8,3)
        integer :: i, j, k, m

        do k = 1, 7
            theta = max(0,k-3)*pi/6
            do j = 1, 3
                do i = 1, 3
                    m = 9*(k-1)+3*(j-1)+i
                    section = [width(k)*(i-2),depth(k)*(j-2),0.0_rk]
                    if (i/=2.and.j/=2) section = 0.72_rk*section
                    p(m,:) = [section(1), y(k)+section(2)*cos(theta), z(k)-section(2)*sin(theta)]
                end do
            end do
        end do
        call blocks(1)%define(degree=[2,2,3], counts=[3,3,7], points=p)
        do k = 1, 2
            tip(:,1) = (2*k-3)*3.0_rk + [-2,2,-2,2,-1,1,-1,1]
            tip(:,2) = [-8,-8,-3,-3,-9,-9,-8,-8]
            tip(:,3) = [55,55,55,55,64,64,64,64]
            call blocks(k+1)%define(counts=[2,2,2], points=tip)
        end do
        ! The mane follows the rear edge of the neck.
        do k = 1, 4
            m = (k-1)*4
            tip(1:4,1) = [-2,2,-2,2]
            tip(1:4,2) = y(k)-depth(k) + [-2,-2,5,5]
            tip(1:4,3) = z(k)
            p(m+1:m+4,:) = tip(1:4,:)
        end do
        call blocks(4)%define(counts=[2,2,4], points=p(:16,:))
    end subroutine horse

    ! Helpers for building and validating this project.

    function numbered(label, i) result(name)
        character(*), intent(in) :: label
        integer, intent(in) :: i
        character(:), allocatable :: name
        character(8) :: number

        write (number, "(i0)") i
        name = label // " " // trim(number)
    end function numbered

    ! The first use defines the material. Subsequent objects share that definition.
    subroutine finish_part(added, finish, value, item)
        type(target), intent(in) :: added
        character(*), intent(in) :: finish
        type(material), optional, intent(in) :: value
        type(target), optional, intent(out) :: item

        call check(project%err)
        if (present(value)) then
            call project%set_material(added, value, finish)
        else
            call project%assign_material(added, finish)
        end if
        call check(project%err)
        if (present(item)) item = added
    end subroutine finish_part

    subroutine part(body, label, finish, value, item)
        type(volume_t), intent(in) :: body
        character(*), intent(in) :: label, finish
        type(material), optional, intent(in) :: value
        type(target), optional, intent(out) :: item
        type(target) :: added

        call check(body%err)
        call project%add(body, added, label)
        call finish_part(added, finish, value, item)
    end subroutine part

    subroutine beam(origin, lengths, label, finish, value, item)
        real(rk), intent(in) :: origin(3), lengths(3)
        character(*), intent(in) :: label, finish
        type(material), optional, intent(in) :: value
        type(target), optional, intent(out) :: item
        type(frame_t) :: placement
        type(volume_t) :: body

        placement%origin = origin
        call body%box(lengths, [2, 2, 2], frame=placement)
        call part(body, label, finish, value, item)
    end subroutine beam

    ! Mesh only groups with connected interfaces.
    subroutine group(members, label, joints, cells, patch_cells)
        type(selection_t), intent(in) :: members
        character(*), intent(in) :: label
        type(connection_t), optional, intent(in) :: joints(:)
        integer, optional, intent(in) :: cells(:), patch_cells(:,:)
        type(target) :: assembly, mesh

        call project%join(members, assembly, label, joints)
        call check(project%err)
        if (.not. present(cells) .and. .not. present(patch_cells)) return
        if (.not. present(joints)) error stop "A conforming mesh needs explicit connections"
        call project%generate_mesh(assembly, cells, mesh, conforming=.true., patch_cells=patch_cells)
        call check(project%err)
    end subroutine group

    subroutine check(issue)
        type(diagnostic), intent(in) :: issue

        if (.not. issue%ok) error stop issue%get_message()
    end subroutine check

    subroutine verify_meshes(project)
        type(document_t), target, intent(inout) :: project
        type(target) :: mesh
        integer :: i, scanned, total, inverted, near, offset

        do i = 1, project%mesh_count()
            call mesh%mesh(i)
            offset = 0
            do
                call project%mesh_quality(mesh, scanned, total, inverted, near, offset=offset)
                call check(project%err)
                if (scanned <= 0 .or. inverted + near /= 0) then
                    error stop "Check the orientation and spacing of the example mesh"
                end if
                offset = offset + scanned
                if (offset >= total) exit
            end do
            print "(a,i0,a,i0,a)", "Mesh ", i, " passed quality checks on ", total, " cells."
        end do
    end subroutine verify_meshes

end program example_chess
