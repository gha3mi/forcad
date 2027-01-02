!> A six-string set-neck electric. X=0 is the nominal bridge line and X=640 the nut witness.
!! The strings run from treble to bass in increasing Y. Dimensions are millimetres.
program example_guitar
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use forcad_core, only: diagnostic, rk, model, connection_t => connection, volume_t => volume, surface_t => surface, &
        curve_t => curve, frame_t => frame
    use forcad_render, only: material, light_t => light
    use forcad_studio, only: application, document_t => document, selection_t => selection, target
    implicit none(type, external)

    ! All lengths are in millimetres.
    real(rk), parameter :: pi = acos(-1.0_rk), z_axis(3) = [0, 0, 1]
    real(rk), parameter :: scale_length = 640.0_rk, board_end = 172.0_rk, heel = 278.0_rk
    real(rk), parameter :: core_half = 40.0_rk, tenon_half = 28.0_rk, pocket = -18.0_rk
    real(rk), parameter :: radius = 305.0_rk, fret_height = 1.15_rk, nut_width = 5.0_rk
    real(rk), parameter :: string_pitch = 10.6_rk, nut_pitch = 7.0_rk, post_radius = 3.0_rk
    real(rk), parameter :: head_face = -5.0_rk, anchor_x = -35.0_rk, anchor_z = 5.5_rk
    real(rk), parameter :: pickups(2) = [44,135]
    integer, parameter :: fret_count = 22
    type :: string_run
        real(rk) :: r, anchor(3), saddle(3), nut(3), tangent(3), post(3)
    end type string_run
    character(*), parameter :: maple = "Amber maple", back = "Mahogany", ivory = "Ivory binding"
    character(*), parameter :: dark = "Ebony", metal = "Nickel", gold = "Brass", pearl = "Mother of pearl"

    character(*), parameter :: output = "build/guitar.fcad"
    real(dp), parameter :: camera_eye(3) = [-0.50_dp, -0.47_dp, 1.0_dp], vertical(3) = [1, 2, 0]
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

    call build_guitar()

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

    subroutine build_guitar()
        type(string_run) :: runs(6)

        call layout(runs)
        call soundbox()
        call fingerboard(runs)
        call headstock(runs)
        call pickup(pickups(1), "Bridge pickup", runs)
        call pickup(pickups(2), "Neck pickup", runs)
        call bridge(runs)
        call controls()
        call strings(runs)
    end subroutine build_guitar

    pure function fret_x(index) result(x)
        integer, intent(in) :: index
        real(rk) :: x

        x = scale_length*2.0_rk**(-index/12.0_rk)
    end function fret_x

    ! Quadratic crown with a 305 mm radius of curvature on the centreline.
    elemental function crown(y) result(z)
        real(rk), intent(in) :: y
        real(rk) :: z

        z = 10-y*y/(2*radius)
    end function crown

    pure function point_at(x, start, finish) result(p)
        real(rk), intent(in) :: x, start(3), finish(3)
        real(rk) :: p(3)

        p = start+(finish-start)*((x-start(1))/(finish(1)-start(1)))
    end function point_at

    subroutine layout(runs)
        type(string_run), intent(out) :: runs(6)
        ! String diameters in thousandths of an inch. The saddle setbacks are
        ! initial intonation settings for three plain and three wound strings.
        real(rk), parameter :: gauge(6) = [10,13,17,26,36,46]
        real(rk), parameter :: setback(6) = [1.0_rk,1.8_rk,2.7_rk,1.6_rk,2.5_rk,3.8_rk]
        real(rk) :: y, action, fraction, side, d(2), arm, p(3), length2
        integer :: i, row

        if (abs(fret_x(12)-scale_length/2)>1.0e-8_rk) error stop "Invalid octave"
        do i = 1, 6
            associate (run => runs(i))
                run%r = gauge(i)*0.0254_rk/2
                y = (i-3.5_rk)*nut_pitch
                run%nut = [scale_length,y,crown(y)+fret_height+run%r+0.22_rk+0.036_rk*(i-1)]
                y = (i-3.5_rk)*string_pitch
                run%anchor = [anchor_x,y,anchor_z]
                run%saddle = [-setback(i),y,0.0_rk]

                ! Solve for the saddle height from underside clearance at the twelfth fret.
                action = 1.50_rk+0.09_rk*(i-1)
                fraction = (scale_length-fret_x(12))/(scale_length+setback(i))
                p = point_at(fret_x(12), run%nut, run%saddle)
                run%saddle(3) = (action+crown(p(2))+fret_height+run%r-p(3))/fraction

                ! Choose the inner of the two tangents from the slot to the tuning post.
                row = min(i,7-i)-1
                side = sign(1.0_rk,y)
                run%post = [678+35.0_rk*row,side*(23-5*row),6.5_rk-1.6_rk*row]
                d = run%nut(1:2)-run%post(1:2)
                length2 = dot_product(d,d)
                arm = post_radius+run%r
                run%tangent = run%post
                run%tangent(1:2) = run%post(1:2)+arm*(arm*d+side*sqrt(length2-arm**2)*[-d(2),d(1)])/length2

            end associate
        end do
    end subroutine layout

    ! Independent carved wings share a fixed-width centre block. Moving the outer
    ! edge about each glue line keeps the neck mortise and pickup routes unchanged.
    subroutine soundbox()
        integer, parameter :: nu = 15, nv = 6
        real(rk), parameter :: x(nu) = [-179,-171,-153,-118,-56,6,56,94,125,170,208,240,259,271,278]
        real(rk), parameter :: width(nu) = [80,109,141,166,172,166,102,88,103,156,147,129,114,89,68]
        real(rk), parameter :: bow(nu) = [2,2,2,2,1,0,0,0,0,0,0,-1,-1,-1,-1]
        real(rk), parameter :: span(nv) = [0,22,47,72,92,100]/100.0_rk
        real(rk), parameter :: arch(nv) = [0,0,-2,-8,-12,-13]
        real(rk), parameter :: levels(5) = [-50,-20,-16,-14,-13], inset(5) = [3,0,3,5,6]
        character(16), parameter :: stock(4) = [character(16) :: "back","binding","purfling","carved cap"]
        character(24) :: names(8)
        character(:), allocatable :: label, hand
        type(model) :: design
        type(volume_t) :: layer
        type(connection_t) :: joints(3)
        type(selection_t) :: added, wing
        real(rk) :: net(nu,nv,2,3), t
        integer :: i, j, k, row, side, n, level

        call design%set_parameter("BodyWidth", "340 mm")
        call design%set_parameter("WingRatio", "(BodyWidth - 80 mm) / (260 mm)")
        n = 0
        do side = 1, -1, -2
            if (side==1) then
                hand = "Bass "
            else
                hand = "Treble "
            end if
            do i = 1, 4
                n = n+1
                do k = 1, 2
                    level = i+k-1
                    do j = 1, nv
                        row = merge(j,nv+1-j,side==1)
                        t = span(row)
                        net(:,j,k,1) = x+bow*t*t
                        net(:,j,k,2) = side*(core_half+t*(width-core_half-inset(level)))
                        net(:,j,k,3) = levels(level)
                        if (level==5) net(:,j,k,3) = arch(row)
                    end do
                end do
                call layer%define(degree=[3,3,1], counts=[nu,nv,2], points=reshape(net, [nu*nv*2,3]))
                call check(layer%err)
                label = numbered("Wing stock", n)
                names(n) = hand // stock(i)
                call design%add_snapshot(label, layer)
                call design%scale(names(n), label, [character(10) :: "1","WingRatio","1"], &
                    pivot=[0.0_rk,side*core_half,0.0_rk])
                if (.not. design%err%ok) error stop design%message()
            end do
        end do
        call project%add(design, names, added)
        call check(project%err)
        call project%set_material(added%at(1), material(rgb=[107,39,23], clearcoat=0.46_dp), back)
        call check(project%err)
        call project%set_material(added%at(2), material(rgb=[255,225,164], roughness=0.35_dp), ivory)
        call check(project%err)
        call project%set_material(added%at(3), material(rgb=[32,21,24], roughness=0.32_dp), dark)
        call check(project%err)
        call project%set_material(added%at(4), material(rgb=[236,108,32], clearcoat=0.58_dp, roughness=0.29_dp), maple)
        call check(project%err)
        call project%set_texture(maple, pixels=256, field="min(1,0.45+0.25*noise(6*u,90*v+3*sin(7*u))" // &
            "+0.33*noise(45*u+2*sin(12*abs(v-0.5)),5*abs(v-0.5))+0.065*cos(450*v+5*sin(6*u)))")
        call check(project%err)
        call project%set_texture(back, pixels=128, field="0.77+0.23*noise(7*u,73*v+2*cos(9*u))")
        call check(project%err)
        call project%assign_material(added%at(5), back)
        call check(project%err)
        call project%assign_material(added%at(6), ivory)
        call check(project%err)
        call project%assign_material(added%at(7), dark)
        call check(project%err)
        call project%assign_material(added%at(8), maple)
        call check(project%err)
        do i = 1, 3
            call joints(i)%define(i, 6, i+1, 5)
        end do
        do n = 0, 4, 4
            do i = 1, 4
                call wing%add(added%at(n+i))
            end do
            call group(wing, merge("Bass wing  ","Treble wing",n==0), joints, [52,15,2])
            call wing%clear()
        end do
        call centre_block()
    end subroutine soundbox

    ! The 18 mm deep seats remain open for the two pickup cartridges and the
    ! rectangular tenon. All three register on the same mahogany floor.
    subroutine centre_block()
        type(selection_t) :: assembly
        real(rk), parameter :: left(3) = [-179.0_rk,pickups+20], right(3) = [pickups-20,board_end]
        real(rk), parameter :: w(2) = core_half
        type(volume_t) :: body
        integer :: i

        body = blank([-179.0_rk,heel], w, [pocket,pocket], 50+pocket)
        call add(assembly, body, "Centre block", back)
        do i = 1, 3
            body = blank([left(i),right(i)], w, [0.0_rk,0.0_rk], -pocket)
            call add(assembly, body, numbered("Maple land",i), maple)
        end do
        do i = -1, 1, 2
            body = blank([board_end,heel], (w-tenon_half)/2, [0.0_rk,0.0_rk], -pocket)
            call body%transform(offset=[0.0_rk,i*(core_half+tenon_half)/2,0.0_rk])
            call add(assembly, body, merge("Bass cheek  ","Treble cheek",i==1), maple)
        end do
        call group(assembly, "Routed centre block")
    end subroutine centre_block

    subroutine add(members, body, label, finish, value)
        type(selection_t), intent(inout) :: members
        type(volume_t), intent(in) :: body
        character(*), intent(in) :: label, finish
        type(material), optional, intent(in) :: value
        type(target) :: item

        call part(body, label, finish, value, item)
        call members%add(item)
    end subroutine add

    ! A symmetric blank with independently specified half-widths and heights.
    function blank(x, widths, top, depth) result(body)
        real(rk), intent(in) :: x(:), widths(:), top(:), depth
        type(volume_t) :: body
        real(rk) :: net(4*size(x),3)
        integer :: n

        n = size(x)
        net(:,1) = [x,x,x,x]
        net(:,2) = [-widths,widths,-widths,widths]
        net(:,3) = [top-depth,top-depth,top,top]
        call body%define(degree=[min(n-1,3),1,1], counts=[n,2,2], points=net)
    end function blank

    function plate(x, y, z, length, width, height, radius) result(body)
        real(rk), intent(in) :: x, y, z, length, width, height, radius
        type(volume_t) :: body
        real(rk) :: a, b, d

        a = length/2
        b = width/2
        d = radius
        body = blank(x+[-a,-a+0.04_rk*d,-a+d,-a+2*d,a-2*d,a-d,a-0.04_rk*d,a], &
            [b-d,b-0.4_rk*d,b,b,b,b,b-0.4_rk*d,b-d], spread(z+height,1,8), height)
        call body%transform(offset=[0.0_rk,y,0.0_rk])
    end function plate

    function disc(x, y, z, radius, height) result(body)
        real(rk), intent(in) :: x, y, z, radius, height
        type(volume_t) :: body

        call body%ring([x,y,z], radius, 0.05_rk, height)
    end function disc

    function inlay(x, y, z, a, b) result(body)
        real(rk), intent(in) :: x, y, z, a, b
        type(volume_t) :: body
        real(rk) :: net(8,3)

        net(:,1) = x + [0.0_rk,a,-a,0.0_rk,0.0_rk,a,-a,0.0_rk]
        net(:,2) = y + [-b,0.0_rk,0.0_rk,b,-b,0.0_rk,0.0_rk,b]
        net(1:4,3) = z-0.7_rk
        net(5:,3) = z
        call body%define(counts=[2,2,2], points=net)
    end function inlay

    ! The nut and saddles share the same groove construction. Both relieve
    ! away from the contact line so the string only bears on the witness.
    function guide(run, nut) result(body)
        type(string_run), intent(in) :: run
        logical, intent(in) :: nut
        type(volume_t) :: body
        real(rk) :: p(3,8,2,3), x(3), h(3), y, b, d, offset, z, lead(3)
        integer :: i

        d = run%r+0.07_rk
        if (nut) then
            x = scale_length+nut_width*[0.0_rk,0.5_rk,1.0_rk]
            y = run%nut(2)
            h = run%nut(3)-run%r-[0.0_rk,0.68_rk,1.36_rk]
            b = nut_pitch/2
            z = 4
        else
            x = run%saddle(1)+[-4,0,4]
            y = run%saddle(2)
            h = run%saddle(3)-run%r-[1.8_rk,0.0_rk,1.0_rk]
            b = 4.5_rk
            z = 6
        end if
        do i = 1, 3
            offset = 0
            if (nut) then
                lead = point_at(x(i),run%nut,run%tangent)
                offset = lead(2)-y
            end if
            p(i,:,1,1) = x(i)
            p(i,:,1,2) = y+[-b,-1.7_rk*d,-1.12_rk*d,-d,d,1.12_rk*d,1.7_rk*d,b]
            p(i,2:7,1,2) = p(i,2:7,1,2)+offset
            p(i,:,1,3) = z
            p(i,:,2,:) = p(i,:,1,:)
            p(i,:,2,3) = h(i)+run%r*[1,1,1,0,0,1,1,1]
        end do
        call body%define(degree=[1,1,1], counts=[3,8,2], points=reshape(p,[48,3]))
    end function guide

    ! Verify the generated fret crown at each string crossing. Include every
    ! previously stopped note in the static clearance test, as well as open strings.
    subroutine verify_fret(body, index, half_width, runs)
        type(volume_t), intent(in) :: body
        integer, intent(in) :: index
        real(rk), intent(in) :: half_width
        type(string_run), intent(in) :: runs(6)
        real(rk) :: p(3), start(3), crest(3), gap
        integer :: i, j

        do i = 1, 6
            associate (run => runs(i))
                p = point_at(fret_x(index),run%nut,run%saddle)
                if (abs(p(2))+run%r>=half_width) error stop "String outside fingerboard"
                crest = body%evaluate([0.5_rk,0.5_rk*(1+p(2)/half_width),1.0_rk])
                if (abs(crest(1)-p(1))>1.0e-7_rk) error stop "Incorrect fret station"
                gap = p(3)-run%r-crest(3)
                if (gap<=0) error stop "Open string touches fret"
                if (index==12 .and. abs(gap-1.50_rk-0.09_rk*(i-1))>1.0e-7_rk) then
                    error stop "Incorrect twelfth fret action"
                end if
                do j = 1, index-1
                    start = point_at(fret_x(j),run%nut,run%saddle)
                    start(3) = crown(start(2))+fret_height+run%r
                    p = point_at(crest(1),start,run%saddle)
                    if (p(3)-run%r<=crest(3)) error stop "Stopped string touches a later fret"
                end do
            end associate
        end do
    end subroutine verify_fret

    subroutine fingerboard(runs)
        type(string_run), intent(in) :: runs(6)
        real(rk), parameter :: neck(6) = [heel,290.0_rk,320.0_rk,510.0_rk,615.0_rk,scale_length+nut_width]
        real(rk), parameter :: depths(6) = [22,22,18,16,15,16]
        type(volume_t) :: body
        type(selection_t) :: wood, frets, markers
        real(rk) :: points(6,5,2,3), arch(3,3,2,3), x, y, w, p, q, f
        integer :: i, j

        body = blank([board_end,heel], [tenon_half,tenon_half], [4.0_rk,4.0_rk], 4-pocket)
        call add(wood, body, "Glued neck tenon", back)
        do i = 1, 6
            w = max(22.0_rk,22+6*(scale_length-neck(i))/(scale_length-board_end))
            points(i,:,:,1) = neck(i)
            points(i,:,2,2) = w*[-1.0_rk,-0.82_rk,0.0_rk,0.82_rk,1.0_rk]
            points(i,:,1,2) = points(i,:,2,2)
            points(i,:,1,3) = 4-depths(i)*[0.18_rk,1.0_rk,1.14_rk,1.0_rk,0.18_rk]
            if (i==1) points(i,:,1,3) = pocket
            points(i,:,2,3) = 4
        end do
        call body%define(degree=[3,3,1], counts=[6,5,2], points=reshape(points,[60,3]))
        call add(wood, body, "Sculpted heel and neck", back)

        ! The middle Bezier coefficient of a squared linear taper is the
        ! product of the end widths. This preserves the radius along the neck.
        do i = 1, 3
            w = 28-3*(i-1)
            p = merge(28*22.0_rk,w*w,i==2)/(2*radius)
            arch(i,:,:,1) = board_end+(i-1)*(scale_length-board_end)/2
            arch(i,:,1,2) = [-w,0.0_rk,w]
            arch(i,:,2,2) = arch(i,:,1,2)
            arch(i,:,1,3) = 4
            arch(i,:,2,3) = [10-p,10+p,10-p]
        end do
        call body%define(degree=[2,2,1], counts=[3,3,2], points=reshape(arch,[18,3]))
        call add(wood, body, "Radiused ebony fingerboard", dark)
        do i = 1, 6
            call add(wood, guide(runs(i),.true.), numbered("Nut slot",i), ivory)
        end do
        call group(wood, "Set neck")

        do i = 1, fret_count
            x = fret_x(i)
            w = 22+6*(scale_length-x)/(scale_length-board_end)-0.25_rk
            p = w*w/(2*radius)
            do j = 1, 3
                arch(j,:,:,1) = x+(j-2)*1.15_rk
                arch(j,:,1,2) = [-w,0.0_rk,w]
                arch(j,:,2,2) = arch(j,:,1,2)
                arch(j,:,1,3) = [10-p,10+p,10-p]
                f = merge(2*fret_height-0.18_rk,0.18_rk,j==2)
                arch(j,:,2,3) = arch(j,:,1,3)+f
            end do
            call body%define(degree=[2,2,1], counts=[3,3,2], points=reshape(arch,[18,3]))
            call verify_fret(body, i, w, runs)
            if (i == 1) then
                call add(frets, body, "Fret 1", metal, material(rgb=[215,225,231], metallic=0.58_dp, roughness=0.25_dp))
            else
                call add(frets, body, numbered("Fret",i), metal)
            end if
            q = (fret_x(i-1)+x)/2
            y = min(5.5_rk,0.26_rk*(fret_x(i-1)-x))
            select case (i)
            case (3)
                call add(markers, inlay(q,0.0_rk,10.05_rk,y,10.0_rk), "Third fret", pearl, &
                    material(rgb=[249,238,215], clearcoat=0.49_dp))
            case (5,7,9,15,17,19,21)
                call add(markers, inlay(q,0.0_rk,10.05_rk,y,10.0_rk), numbered("Diamond",i), pearl)
            case (12)
                call add(markers, disc(q,-9.0_rk,9.3_rk,3.8_rk,0.7_rk), "Octave treble", pearl)
                call add(markers, disc(q,9.0_rk,9.3_rk,3.8_rk,0.7_rk), "Octave bass", pearl)
            case default
                continue
            end select
        end do
        call group(frets, "Equal temperament")
        call group(markers, "Position markers")
    end subroutine fingerboard

    subroutine headstock(runs)
        type(string_run), intent(in) :: runs(6)
        real(rk), parameter :: x(10) = [645,651,659,670,700,745,765,777,785,788]
        real(rk), parameter :: widths(10) = [22,23,37,40,37,31,34,35,23,8]
        real(rk), parameter :: top(10) = [4,4,-5,-5,-5,-5,-5,-5,-5,-5]
        type(selection_t) :: head, tuners
        type(volume_t) :: body
        real(rk) :: p(3), a, b, z, side
        integer :: i

        call add(head, blank(x,widths,top-2,14.0_rk), "Peghead", back)
        call add(head, blank(x,widths,top-1,1.0_rk), "Peghead binding", ivory)
        call add(head, blank(x,widths-2,top,1.0_rk), "Peghead face", dark)
        body = inlay(727.0_rk,0.0_rk,head_face+0.2_rk,24.0_rk,9.0_rk)
        call add(head, body, "Compass inlay", pearl)
        body = inlay(727.0_rk,0.0_rk,head_face+0.4_rk,12.0_rk,5.0_rk)
        call add(head, body, "Compass needle", gold, material(rgb=[244,185,87], metallic=0.52_dp, roughness=0.23_dp))
        call group(head, "Inlaid headstock")

        do i = 1, 6
            p = runs(i)%post
            a = p(1)
            b = p(2)
            z = head_face
            side = sign(1.0_rk,b)
            call add(tuners, disc(a,b,z-24,10.0_rk,8.0_rk), numbered("Gear case",i), gold)
            call add(tuners, disc(a,b,z,8.0_rk,3.0_rk), numbered("Ferrule",i), gold)
            call add(tuners, disc(a,b,z+3,post_radius,p(3)-z+1), numbered("Winding post",i), metal)
            call add(tuners, disc(a,b,p(3)+4,4.0_rk,1.3_rk), numbered("Post cap",i), gold)
            body = disc(0.0_rk,0.0_rk,0.0_rk,3.8_rk,28.0_rk)
            call body%transform(angles=[-side*pi/2,0.0_rk,0.0_rk], offset=[a,b,z-21])
            call add(tuners, body, numbered("Worm shaft",i), metal)
            body = plate(a,b+32*side,z-26,24.0_rk,15.0_rk,10.0_rk,5.0_rk)
            call add(tuners, body, numbered("Tuning key",i), gold)
        end do
        call group(tuners, "Machine heads")
    end subroutine headstock

    subroutine pickup(x, label, runs)
        real(rk), intent(in) :: x
        character(*), intent(in) :: label
        type(string_run), intent(in) :: runs(6)
        type(selection_t) :: coils
        integer :: side, i, index
        real(rk) :: xc, p(3), last(3), travel, pole

        call add(coils, plate(x,0.0_rk,pocket,39.0_rk,79.0_rk,3.0_rk,3.0_rk), label // " baseplate", gold)
        do side = -1, 1, 2
            xc = x+9.5_rk*side
            index = (side+3)/2
            call add(coils, plate(x+22.0_rk*side,0.0_rk,0.0_rk,4.0_rk,94.0_rk,5.0_rk,0.8_rk), &
                numbered(label // " rail",index), ivory)
            call add(coils, plate(x,43.5_rk*side,0.0_rk,40.0_rk,7.0_rk,5.0_rk,2.0_rk), &
                numbered(label // " ear",index), ivory)
            call add(coils, plate(xc,0.0_rk,pocket+3,18.3_rk,76.0_rk,22.6_rk,4.5_rk), &
                numbered(label // " bobbin",index), dark)
            call add(coils, disc(x,43.5_rk*side,5.0_rk,2.6_rk,1.0_rk), numbered(label // " screw",index), metal)
            do i = 1, 6
                ! Give each pole clearance even when stopped at the last fret.
                associate (run => runs(i))
                    last = point_at(fret_x(fret_count), run%nut, run%saddle)
                    last(3) = crown(last(2))+fret_height+run%r
                    p = point_at(xc,last,run%saddle)
                    travel = p(3)-run%r
                    pole = travel-1.9_rk-0.1_rk*(i-1)
                    if (pole<=7.6_rk) error stop "Pickup bobbin too high"
                    call add(coils, disc(xc,p(2),7.6_rk,3.1_rk,pole-7.6_rk), &
                        numbered(label // " pole",6*(index-1)+i), metal)
                end associate
            end do
        end do
        call group(coils, label // " humbucker")
    end subroutine pickup

    subroutine bridge(runs)
        type(string_run), intent(in) :: runs(6)
        type(selection_t) :: members
        type(volume_t) :: body
        real(rk) :: x, y, p(3)
        integer :: i, j

        call add(members, plate(-1.5_rk,0.0_rk,0.0_rk,22.0_rk,84.0_rk,3.0_rk,4.0_rk), "Bridge plate", gold)
        call add(members, plate(7.5_rk,0.0_rk,3.0_rk,4.0_rk,68.0_rk,7.0_rk,1.0_rk), "Adjustment rail", gold)
        call add(members, plate(-41.0_rk,0.0_rk,0.0_rk,16.0_rk,88.0_rk,1.5_rk,3.0_rk), "Tailpiece base", gold)
        do i = 1, 2
            y = (2*i-3)*37.0_rk
            call add(members, disc(-1.5_rk,y,3.0_rk,4.0_rk,3.0_rk), numbered("Bridge stud",i), metal)
            call add(members, disc(-41.0_rk,y,1.5_rk,4.5_rk,3.0_rk), numbered("Tailpiece stud",i), metal)
        end do
        do i = 1, 6
            x = runs(i)%saddle(1)
            y = runs(i)%saddle(2)
            call add(members, guide(runs(i),.false.), numbered("Compensated saddle",i), metal)
            do j = 1, 2
                call add(members, disc(x,y+(2*j-3)*2.8_rk,3.0_rk,1.1_rk,3.0_rk), &
                    numbered("Height adjuster",2*(i-1)+j), metal)
            end do
            body = disc(0.0_rk,0.0_rk,0.0_rk,1.2_rk,5.5_rk-x)
            call body%transform(angles=[0.0_rk,pi/2,0.0_rk],offset=[x+4,y,8.0_rk])
            call add(members, body, numbered("Intonation screw",i), metal)
            body = disc(0.0_rk,0.0_rk,0.0_rk,2.1_rk,1.5_rk)
            call body%transform(angles=[0.0_rk,pi/2,0.0_rk],offset=[9.5_rk,y,8.0_rk])
            call add(members, body, numbered("Screw head",i), metal)

            ! The bore opens on the bridge side of the stopbar. A ball end
            ! seats against the opposite face, twelve millimetres aft.
            p = runs(i)%anchor-[12.0_rk,0.0_rk,0.0_rk]
            call body%ring(0*z_axis,4.0_rk,1.1_rk,12.0_rk)
            call body%transform(angles=[0.0_rk,pi/2,0.0_rk],offset=p)
            call add(members, body, numbered("Tailpiece barrel",i), gold)
            body = disc(0.0_rk,0.0_rk,0.0_rk,2.6_rk,3.0_rk)
            call body%transform(angles=[0.0_rk,-pi/2,0.0_rk],offset=p)
            call add(members, body, numbered("Ball end",i), metal)
        end do
        call group(members, "Adjustable hardtail")
    end subroutine bridge

    subroutine controls()
        real(rk), parameter :: knobs(2,3) = reshape([-43,-73,-98,-68,-90,-110],[2,3])
        type(selection_t) :: members
        type(volume_t) :: body
        real(rk) :: x, y, angle
        integer :: i

        do i = 1, 3
            x = knobs(1,i)
            y = knobs(2,i)
            call add(members, disc(x,y,-14.0_rk,17.0_rk,16.0_rk), numbered("Dial skirt",i), dark)
            call add(members, disc(x,y,2.0_rk,14.2_rk,10.0_rk), numbered("Control knob",i), gold)
            call add(members, disc(x,y,12.0_rk,11.0_rk,1.0_rk), numbered("Dial face",i), dark)
            angle = pi*(0.5_rk*i-0.8_rk)
            body = plate(6.7_rk,0.0_rk,13.0_rk,8.0_rk,2.0_rk,0.5_rk,0.5_rk)
            call body%transform(angles=[0.0_rk,0.0_rk,angle],offset=[x,y,0.0_rk])
            call add(members, body, numbered("Pointer",i), pearl)
        end do
        call add(members, disc(176.0_rk,83.0_rk,-13.0_rk,17.0_rk,15.0_rk), "Selector plate", ivory)
        call add(members, disc(176.0_rk,83.0_rk,2.0_rk,9.0_rk,4.0_rk), "Toggle collar", gold)
        call add(members, disc(176.0_rk,83.0_rk,6.0_rk,3.0_rk,8.0_rk), "Toggle stem", metal)
        call add(members, disc(176.0_rk,83.0_rk,14.0_rk,5.0_rk,11.0_rk), "Toggle tip", dark)
        call group(members, "Pickup selector and controls")
    end subroutine controls

    subroutine strings(runs)
        type(string_run), intent(in) :: runs(6)
        type(selection_t) :: wires
        real(rk) :: gauge_radius
        integer :: i

        do i = 1, 6
            associate (run => runs(i))
                gauge_radius = run%r
                call wire(wires, gauge_radius, run%anchor-[12.0_rk,0.0_rk,0.0_rk], run%anchor, numbered("Ball lead",i))
                call wire(wires, gauge_radius, run%anchor, run%saddle, numbered("Afterlength",i))
                call wire(wires, gauge_radius, run%saddle, run%nut, numbered("String",i))
                call wire(wires, gauge_radius, run%nut, run%tangent, numbered("Lead",i))
                call winding(wires, run, numbered("Post winding",i))
            end associate
        end do
        call group(wires, "Six strings")
    end subroutine strings


    subroutine winding(wires, run, label)
        type(selection_t), intent(inout) :: wires
        type(string_run), intent(in) :: run
        character(*), intent(in) :: label
        type(curve_t) :: profile
        type(surface_t) :: strand
        type(frame_t) :: placement
        type(target) :: item
        real(rk), allocatable :: net(:,:)
        real(rk) :: normal(3), side
        integer :: j, n, rows
        logical :: ok

        side = sign(1.0_rk,run%post(2))
        normal = run%tangent-run%nut
        normal(3) = 0
        call placement%from_normal(run%tangent, normal, ok)
        if (.not.ok) error stop "Invalid tuner tangent"
        call profile%circle(0*z_axis, run%r, frame=placement)
        call strand%revolve(profile, run%post, z_axis, side*4*pi, single_turn=.false.)
        if (.not.strand%err%ok) error stop strand%err%get_message()
        ! Lift each control row to approximate two turns with one gauge
        ! plus 0.1 mm clearance between adjacent wraps.
        net = strand%control_points()
        n = strand%control_count(1)
        rows = strand%control_count(2)
        do j = 0, rows-1
            net(j*n+1:(j+1)*n,3) = net(j*n+1:(j+1)*n,3)+2*j*(2*run%r+0.1_rk)/(rows-1)
        end do
        call strand%set_control_points(net)
        call skin(strand, label, metal, item=item)
        call wires%add(item)
    end subroutine winding

    subroutine wire(wires, gauge_radius, start, finish, label)
        type(selection_t), intent(inout) :: wires
        real(rk), intent(in) :: gauge_radius
        real(rk), intent(in) :: start(3), finish(3)
        character(*), intent(in) :: label
        type(curve_t) :: profile
        type(surface_t) :: strand
        type(frame_t) :: placement
        type(target) :: item
        logical :: ok

        call placement%from_normal(start, finish-start, ok)
        if (.not. ok) error stop "Invalid guitar string direction"
        call profile%circle(0*z_axis, gauge_radius, frame=placement)
        call strand%extrude(profile, finish-start)
        call skin(strand, label, metal, item=item)
        call wires%add(item)
    end subroutine wire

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

    subroutine skin(sheet, label, finish, value, item)
        type(surface_t), intent(in) :: sheet
        character(*), intent(in) :: label, finish
        type(material), optional, intent(in) :: value
        type(target), optional, intent(out) :: item
        type(target) :: added

        call check(sheet%err)
        call project%add(sheet, added, label)
        call finish_part(added, finish, value, item)
    end subroutine skin

    ! Mesh only groups with connected interfaces.
    subroutine group(members, label, joints, cells)
        type(selection_t), intent(in) :: members
        character(*), intent(in) :: label
        type(connection_t), optional, intent(in) :: joints(:)
        integer, optional, intent(in) :: cells(:)
        type(target) :: assembly, mesh

        call project%join(members, assembly, label, joints)
        call check(project%err)
        if (.not. present(cells)) return
        if (.not. present(joints)) error stop "A conforming mesh needs explicit connections"
        call project%generate_mesh(assembly, cells, mesh, conforming=.true.)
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

end program example_guitar
