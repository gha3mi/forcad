!> Open-wheel single seater. X runs aft, Y across the track and Z upwards from the road.
program example_formula
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use forcad_core, only: diagnostic, rk, surface_t => surface, volume_t => volume, curve_t => curve, &
        connection_t => connection, frame_t => frame, world_frame, model, minimum_twist
    use forcad_render, only: material, light_t => light
    use forcad_studio, only: application, document_t => document, selection_t => selection, target
    implicit none(type, external)

    ! All lengths are in millimetres.
    real(rk), parameter :: pi = acos(-1.0_rk)
    character(*), parameter :: paint = "Racing red", accent = "Pearl white", carbon = "Carbon graphite"
    character(*), parameter :: rubber = "Slick compound", alloy = "Titanium", dark = "Satin black"
    character(6), parameter :: side(2) = ["Left  ", "Right "]
    integer, parameter :: axle(2) = [-1650,1800], half_track(2) = [842,801], tyre_half(2) = [154,195]
    integer, parameter :: rolling_radius = 362, hinge(3) = [2478,0,955]
    integer, parameter :: upright_offset = 22
    real(rk), parameter :: origin(3) = 0

    character(*), parameter :: output = "build/formula.fcad"
    real(dp), parameter :: camera_eye(3) = [-0.96_dp, -1.0_dp, 0.61_dp], vertical(3) = [0, 0, 1]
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

    call build_formula()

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

    subroutine build_formula()
        integer :: i

        call monocoque()
        call floor_assembly()
        call front_wing()
        call rear_wing()
        call cockpit()
        call engine_cover()
        do i = 1, 2
            call sidepod(i)
            call suspension(i)
            call wheel(i,1)
            call wheel(i,2)
        end do
    end subroutine build_formula

    ! Build a cubic loft through transverse control sections. The five rows
    ! round the chines without pinching the corner cells of the solid.
    subroutine fairing(body, x, breadth, keel, deck, center)
        type(volume_t), intent(out) :: body
        integer, intent(in) :: x(:), breadth(:), keel(:), deck(:)
        integer, optional, intent(in) :: center(:)
        real(rk), parameter :: beam_fraction(5) = [0.55_rk,0.98_rk,1.05_rk,1.00_rk,0.64_rk]
        real(rk), parameter :: rise(5) = [0.0_rk,0.05_rk,0.4_rk,0.95_rk,1.0_rk]
        real(rk) :: net(size(x),5,5,3), t
        integer :: j, k

        do k = 1, 5
            do j = 1, 5
                t = (j-3)*0.5_rk
                net(:,j,k,1) = x
                net(:,j,k,2) = t*beam_fraction(k)*breadth
                if (present(center)) net(:,j,k,2) = net(:,j,k,2) + center
                net(:,j,k,3) = keel + (deck-keel)*(rise(k) + (0.5_rk-rise(k))*0.11_rk*t**2)
            end do
        end do
        call body%define(degree=[3,3,3], counts=[size(x),5,5], points=reshape(net,[25*size(x),3]))
    end subroutine fairing

    subroutine monocoque()
        type(volume_t) :: body, half, panels(3)
        type(connection_t) :: joints(2)
        type(selection_t) :: nose
        type(target) :: item

        call fairing(body, [-2710,-2678,-2600,-2330,-1840,-1400,-970,-674,-535], &
            [33,86,103,127,149,201,246,288,305], [94,90,88,146,224,184,90,76,76], &
            [149,183,211,274,392,498,568,631,642])
        call body%split(2, 0.39_rk, panels(1), half)
        call half%split(2, 0.61_rk, panels(2), panels(3))
        call part(panels(1), "Left nose", paint, &
            material(rgb=[244,28,40], metallic=0.25_dp, roughness=0.22_dp, clearcoat=0.8_dp), item)
        call nose%add(item)
        call part(panels(2), "Nose stripe", accent, &
            material(rgb=[249,246,233], metallic=0.24_dp, roughness=0.19_dp, clearcoat=0.7_dp), item)
        call nose%add(item)
        call part(panels(3), "Right nose", paint, item=item)
        call nose%add(item)
        call joints(1)%define(1,4,2,3)
        call joints(2)%define(2,4,3,3)
        call group(nose, "Front impact structure", joints, [50,5,10])

    end subroutine monocoque

    ! The central plank and both tunnel roofs have identical X stations.
    ! The inboard edges coincide with the sides of the plank along its
    ! full length. The throat is ahead of the rear axle, then opens aft.
    subroutine floor_assembly()
        integer, parameter :: n = 11
        integer, parameter :: x(n) = [-927,-822,-540,-63,489,977,1298,1509,1717,2082,2312]
        integer, parameter :: width(n) = [436,693,890,902,883,830,664,536,525,530,538]
        integer, parameter :: keel(n) = [77,46,34,32,32,32,32,34,51,138,209]
        integer, parameter :: crown(n) = [95,112,88,52,22,10,9,16,34,47,38]
        real(rk), parameter :: arch(7) = [0.0_rk,0.65_rk,0.97_rk,1.0_rk,0.88_rk,0.39_rk,0.0_rk]
        type(volume_t) :: deck, tunnel
        type(connection_t) :: joints(2)
        type(selection_t) :: floorpan, channels
        type(target) :: item
        real(rk) :: net(n,7,2,3), t
        integer :: i, j, s, k
        character(:), allocatable :: label

        do j = 1, 2
            net(:,j,1,1) = x
            net(:,j,1,2) = (2*j-3)*148
            net(:,j,1,3) = keel
        end do
        net(:,:2,2,:) = net(:,:2,1,:)
        net(:,:2,2,3) = net(:,:2,1,3) + 24
        call deck%define(degree=[3,1,1],counts=[n,2,2],points=reshape(net(:,:2,:,:),[4*n,3]))
        call part(deck,"Central keel",carbon,material(rgb=[52,62,78],metallic=0.32_dp,roughness=0.36_dp),item)
        call floorpan%add(item)
        do i = 1, 2
            label = trim(side(i)) // " "
            s = 2*i-3
            do j = 1, 7
                k = merge(j,8-j,s>0)
                t = real(k-1,rk)/6
                net(:,j,1,1) = x
                net(:,j,1,2) = s*(148 + t*(width-148))
                net(:,j,1,3) = keel + crown*arch(k) + t**4*[44,8,2,0,0,0,8,4,0,-13,-23]
            end do
            net(:,:,2,:) = net(:,:,1,:)
            net(:,:,2,3) = net(:,:,1,3) + 24
            call tunnel%define(degree=[3,3,1],counts=[n,7,2],points=reshape(net,[14*n,3]))
            call part(tunnel,label // "Venturi tunnel",carbon,item=item)
            call floorpan%add(item)
            call joints(i)%define(1,i+2,i+1,5-i)
            call channel_fences(tunnel,s,label,channels)
        end do
        call group(floorpan,"Twin tunnel floor",joints,[54,8,2])
        call group(channels,"Inlet fences and diffuser strakes")
    end subroutine floor_assembly

    ! Derive each fence directly from points on the underside, rather
    ! than intersecting a common rectangular plate with both channels.
    subroutine channel_fences(tunnel,s,label,channels)
        type(volume_t), intent(in) :: tunnel
        integer, intent(in) :: s
        character(*), intent(in) :: label
        type(selection_t), intent(inout) :: channels
        type(volume_t) :: body
        type(target) :: item
        real(rk) :: net(9,2,2,3), p(3), u, v, t, gap
        integer :: i, j, k

        do k = 1, 5
            do i = 1, 9
                t = real(i-1,rk)/8
                if (k<=3) then
                    u = 0.015_rk + 0.225_rk*t
                    v = 0.24_rk*k + 0.16_rk*t
                else
                    u = 0.72_rk + 0.28_rk*t
                    v = 0.36_rk*(k-3) + 0.09_rk*t
                end if
                if (s<0) v = 1-v
                p = tunnel%evaluate([u,v,0.0_rk])
                do j = 1, 2
                    net(i,j,1,:) = p + [0,8*j-12,0]
                    net(i,j,1,3) = min(39.0_rk,p(3)-6)
                    net(i,j,2,:) = p + [0,8*j-12,5]
                end do
            end do
            call body%define(degree=[3,1,1],counts=[9,2,2],points=reshape(net,[36,3]))
            call part(body,numbered(label // "floor fence",k),carbon,item=item)
            call channels%add(item)
        end do

        ! Raised floor edge with an overhanging return. Check both edges
        ! against the conservative cylindrical envelope of the rear slick.
        gap = huge(gap)
        do i = 1, 9
            u = 0.164_rk + 0.42_rk*(i-1)/8
            p = tunnel%evaluate([u,real((s+1)/2,rk),1.0_rk])
            do j = 1, 2
                t = real(merge(j-1,2-j,s>0),rk)
                net(i,j,1,:) = p + [0.0_rk,s*(45*t-17),t*(51-3*i)-9]
                net(i,j,2,:) = net(i,j,1,:) + [0,0,12]
            end do
        end do
        call body%define(degree=[3,1,1],counts=[9,2,2],points=reshape(net,[36,3]))
        call part(body,label // "upturned floor edge",carbon,item=item)
        call channels%add(item)
        do i = 0, 100
            u = real(i,rk)/100
            do j = 0, 1
                p = tunnel%evaluate([u,real((s+1)/2,rk),real(j,rk)])
                gap = min(gap,wheel_gap(p,2))
                p = body%evaluate([u,real((s+1)/2,rk),real(j,rk)])
                gap = min(gap,wheel_gap(p,2))
            end do
        end do
        if (gap<12) error stop "Floor too close to rear slick"
    end subroutine channel_fences

    pure real(rk) function wheel_gap(point,j)
        real(rk), intent(in) :: point(3)
        integer, intent(in) :: j
        real(rk) :: radial, axial

        radial = hypot(point(1)-axle(j),point(3)-rolling_radius)-rolling_radius
        axial = abs(abs(point(2))-half_track(j))-tyre_half(j)-3
        wheel_gap = max(radial,axial)
    end function wheel_gap

    ! A cambered inverted aerofoil at each span station. Nonuniform chord
    ! controls concentrate thickness near the leading edge.
    subroutine wing(body, x, y, z, chord, rise, depth)
        type(volume_t), intent(out) :: body
        integer, intent(in) :: x(:), y(:), z(:), chord(:), rise(:), depth
        ! A small leading land, thin trailing edge and maximum
        ! thickness near a quarter chord. U always increases aft.
        real(rk), parameter :: along(8) = [0.0_rk,0.008_rk,0.052_rk,0.23_rk,0.45_rk,0.73_rk,0.94_rk,1.0_rk]
        real(rk), parameter :: thick(8) = [0.026_rk,0.16_rk,0.34_rk,0.55_rk,0.48_rk,0.30_rk,0.09_rk,0.031_rk]
        real(rk) :: net(8,size(y),2,3)
        integer :: j, k

        do k = 1, 2
            do j = 1, size(y)
                net(:,j,k,1) = x(j) + along*chord(j)
                net(:,j,k,2) = y(j)
                net(:,j,k,3) = z(j) + along**2*rise(j) + (2*k-3)*thick*depth
            end do
        end do
        call body%define(degree=[3,min(3,size(y)-1),1],counts=[8,size(y),2],points=reshape(net,[16*size(y),3]))
    end subroutine wing

    ! Upright foils with independently swept leading and trailing edges.
    subroutine vane(body, fore, aft, z, y, width)
        type(volume_t), intent(out) :: body
        integer, intent(in) :: fore(:), aft(:), z(:), y(:), width
        real(rk) :: net(2,2,size(z),3)
        integer :: j, k

        do k = 1, size(z)
            do j = 1, 2
                net(:,j,k,1) = [fore(k),aft(k)]
                net(:,j,k,2) = y(k) + (2*j-3)*width*0.5_rk
                net(:,j,k,3) = z(k)
            end do
        end do
        call body%define(degree=[1,1,min(size(z)-1,3)], counts=[2,2,size(z)], points=reshape(net,[4*size(z),3]))
    end subroutine vane

    subroutine front_wing()
        type(volume_t) :: body
        type(selection_t) :: assembly
        type(target) :: item
        integer, parameter :: span(11) = [-973,-845,-625,-344,-154,0,154,344,625,845,973]
        integer, parameter :: sweep(11) = [172,119,63,22,0,0,0,22,63,119,172]
        integer, parameter :: arch(11) = [9,40,32,1,0,0,0,1,32,40,9]
        integer, parameter :: load(11) = [0,4,9,13,9,0,9,13,9,4,0]
        character(16), parameter :: trim_color(3) = [character(16) :: carbon,carbon,accent]
        integer :: i, s, j, k
        real(rk) :: point(3), gap

        call wing(body,-2800+sweep,span,83+arch,270-load,31+load,41)
        call part(body, "Front main plane", carbon, item=item)
        call assembly%add(item)
        gap = huge(gap)
        do j = 0, 2
            call wing(body,-2550+sweep+119*j,span,131+arch+j*(48+load),126+load,34+load,23)
            do k = 0, 40
                point = body%evaluate([1.0_rk,real(k,rk)/40,1.0_rk])
                gap = min(gap,wheel_gap(point,1))
            end do
            call part(body, numbered("Front flap", j+1), trim(trim_color(j+1)), item=item)
            call assembly%add(item)
        end do
        do i = 1, 2
            s = 2*i-3
            call vane(body, [-2632,-2627,-2588,-2532], [-2478,-2463,-2443,-2413], &
                [89,117,166,193],s*[75,75,68,64],24)
            call part(body, trim(side(i)) // " nose mount", carbon, item=item)
            call assembly%add(item)
            call vane(body, [-2650,-2640,-2520,-2310,-2175], [-1990,-1994,-2005,-2011,-2029], &
                [57,118,218,292,304],s*[975,970,967,960,956],24)
            do k = 0, 40
                point = body%evaluate([1.0_rk,0.5_rk,real(k,rk)/40])
                gap = min(gap,wheel_gap(point,1))
            end do
            call part(body, trim(side(i)) // " front endplate", paint, item=item)
            call assembly%add(item)
        end do
        if (gap<10) error stop "Front aero package too close to slick"
        call group(assembly, "Front wing")
    end subroutine front_wing

    subroutine rear_wing()
        integer, parameter :: span(7) = [-555,-521,-405,0,405,521,555]
        integer, parameter :: round_up(7) = [58,28,0,-16,0,28,58]
        integer, parameter :: flat(7) = 0
        type(model) :: design
        type(volume_t) :: body, flap, edge, main
        type(frame_t) :: placement
        character(16), parameter :: names(3) = [character(16) :: "Rear flap","Rear lip","Gurney flap"]
        type(selection_t) :: assembly, movable
        type(target) :: item
        integer :: i, s

        call wing(main,2030+round_up,span,761+round_up,313-round_up,74-round_up,61)
        call part(main, "Rear main plane", carbon, item=item)
        call assembly%add(item)
        call wing(body,2110+round_up,span,351+round_up,189+flat,90+flat,35)
        call part(body, "Beam wing", carbon, item=item)
        call assembly%add(item)
        do i = 1, 2
            s = 2*i-3
            call vane(body, [2160,2113,2020,1985,2056], [2302,2410,2547,2558,2534], &
                [339,447,748,956,1011], s*[550,555,561,561,561], 24)
            call body%split(1,0.12_rk,edge,flap)
            call part(edge, trim(side(i)) // " rear wing trim", accent, item=item)
            call assembly%add(item)
            call part(flap, trim(side(i)) // " rear endplate", paint, item=item)
            call assembly%add(item)
            call vane(body, [1920,1981,2189,2100], [2160,2224,2258,2198], &
                [227,434,628,749], s*[81,81,75,75], 27)
            call part(body, trim(side(i)) // " rear pylon", carbon, item=item)
            call assembly%add(item)
            ! The inner face of each stationary cheek is at Y = +/-549.
            ! A short stub shaft bridges the 6 mm running gap to the flap.
            placement%origin = hinge + [0,515*s,0]
            placement%axes = reshape([1,0,0,0,0,-s,0,s,0],[3,3])
            call body%ring(origin,9.0_rk,3.0_rk,67.0_rk,frame=placement)
            call part(body,trim(side(i)) // " flap spindle",carbon,item=item)
            call assembly%add(item)
            call body%ring([0.0_rk,0.0_rk,56.0_rk],21.0_rk,9.0_rk,9.0_rk,frame=placement)
            call part(body,trim(side(i)) // " outboard bearing",accent,item=item)
            call assembly%add(item)
        end do
        call group(assembly, "Rear wing carrier")

        ! Reducing incidence about the rearward pivot lifts the leading
        ! edge away from the fixed plane. The Gurney tab travels with it.
        call wing(body,hinge(1)-184+flat,[-543,-517,-405,0,405,517,543],hinge(3)+flat,211+flat,flat,39)
        call check_flap(main,body)
        call body%split(1,0.82_rk,flap,edge)
        placement = world_frame
        placement%origin = hinge + [23,-541,-1]
        call body%box([4.0_rk,1082.0_rk,15.0_rk],[2,2,2],frame=placement)
        call design%set_parameter("RearFlap", "27 deg")
        call design%add_snapshot("Flap blank",flap)
        call design%add_snapshot("Lip blank",edge)
        call design%add_snapshot("Tab blank",body)
        call design%rotate(names(1),"Flap blank",[0,-1,0],"RearFlap",pivot=hinge)
        call design%rotate(names(2),"Lip blank",[0,-1,0],"RearFlap",pivot=hinge)
        call design%rotate(names(3),"Tab blank",[0,-1,0],"RearFlap",pivot=hinge)
        call project%add(design,names,movable)
        call check(project%err)
        call project%assign_material(movable%at(1),paint)
        call check(project%err)
        call project%assign_material(movable%at(2),accent)
        call check(project%err)
        call project%assign_material(movable%at(3),carbon)
        call check(project%err)
        call group(movable,"Adjustable rear flap")
    end subroutine rear_wing

    ! Compare the highest point of the fixed element and the lowest point
    ! of the rotating element. Independent extrema give a conservative
    ! sampled vertical gap, even where their spanwise controls differ.
    subroutine check_flap(main,flap)
        type(volume_t), intent(in) :: main, flap
        real(rk) :: u, v, p(3), peak, clearance(8:29), angle
        integer :: i,j,k

        peak = -huge(peak)
        clearance = huge(peak)
        do j = 0, 12
            v = real(j,rk)/12
            do i = 0, 40
                u = real(i,rk)/40
                p = main%evaluate([u,v,1.0_rk])
                peak = max(peak,p(3))
                p = flap%evaluate([u,v,0.0_rk]) - hinge
                do k = 8, 29
                    angle = k*pi/180
                    clearance(k) = min(clearance(k),hinge(3) + p(1)*sin(angle) + p(3)*cos(angle))
                end do
            end do
        end do
        clearance = clearance - peak
        if (minval(clearance)<9 .or. clearance(11)<clearance(27)+35) error stop "Check rear flap travel"
    end subroutine check_flap

    ! Struts have circular cross sections normal to their own axes.
    subroutine strut(first, last, radius, label, finish, members)
        integer, intent(in) :: first(3), last(3), radius
        character(*), intent(in) :: label, finish
        type(selection_t), intent(inout) :: members
        type(volume_t) :: tube
        type(frame_t) :: placement
        type(target) :: item
        logical :: ok

        call placement%from_normal(real(first,rk),real(last-first,rk),ok)
        if (.not.ok) error stop "Invalid strut direction"
        call tube%ring(origin,real(radius,rk),real(radius-5,rk),norm2(real(last-first,rk)),frame=placement)
        call part(tube,label,finish,item=item)
        call members%add(item)
    end subroutine strut

    subroutine cockpit()
        type(volume_t) :: body, hoop
        type(surface_t) :: profile, glass
        type(curve_t) :: path
        type(frame_t) :: placement
        type(selection_t) :: tub
        type(target) :: item
        real(rk) :: rail(13,3), net(4,4,3)
        integer :: i, s
        logical :: ok

        call beam([-564.0_rk,-281.0_rk,63.0_rk],[884.0_rk,562.0_rk,83.0_rk], "Seat well", dark, &
            material(rgb=[20,24,31],roughness=0.66_dp), item)
        call tub%add(item)
        call fairing(body,[-502,-321,-145,-25,44,114,169,221,272], &
            [157,181,197,211,213,218,206,191,163],[179,138,118,116,129,207,323,471,527], &
            [247,218,183,180,228,381,554,631,672])
        call part(body,"Seat shell",carbon,item=item)
        call tub%add(item)
        call fairing(body,[162,167,213,263,326],[90,127,164,163,116],[619,568,550,569,605],[694,741,755,748,699])
        call part(body,"Head restraint",dark,item=item)
        call tub%add(item)
        call strut([-544,0,529],[-404,0,538],23,"Steering column",dark,tub)
        call fairing(body,[-439,-407,-381,-375],[65,153,148,105],[496,491,498,514],[583,617,619,604])
        call part(body,"Steering wheel",carbon,item=item)
        call tub%add(item)
        call beam([-377.0_rk,-61.0_rk,530.0_rk],[6.0_rk,122.0_rk,62.0_rk],"Driver display",dark,item=item)
        call tub%add(item)
        do i = 1, 2
            s = 2*i-3
            call vane(body,[-419,-428,-419,-407,-401],[-395,-368,-363,-359,-376], &
                [457,481,535,604,627],s*[113,137,142,146,125],47)
            call part(body,trim(side(i)) // " steering grip",dark,item=item)
            call tub%add(item)
            call fairing(body,[-597,-535,-398,50,203,296,380],[64,72,65,58,86,114,124], &
                [133,88,68,67,67,72,79],[611,645,599,587,673,730,731],s*[203,231,254,265,261,223,203])
            call part(body,trim(side(i)) // " cockpit rim",paint,item=item)
            call tub%add(item)
            call strut([-493,214*s,562],[-404,555*s,688],16,trim(side(i)) // " mirror stay",carbon,tub)
            call fairing(body,[-470,-468,-444,-393,-372],[38,90,121,119,98], &
                [683,652,645,652,661],[714,734,746,743,736],s*[553,553,553,553,553])
            call part(body,trim(side(i)) // " mirror",accent,item=item)
            call tub%add(item)
            ! The mirror follows the rounded corners of the housing.
            net(:,:,1) = -371.5_rk
            net(:,:,2) = 553*s + spread([-59,-85,-85,-59],1,4)*spread([-3,-1,1,3],2,4)/3.0_rk
            net(:,:,3) = spread([675,684,716,723],1,4)
            call glass%define(counts=[4,4],points=reshape(net,[16,3]))
            if (i==1) then
                call skin(glass,"Left mirror glass","Silvered mirror", &
                    material(rgb=[154,183,205],metallic=0.81_dp,roughness=0.10_dp))
            else
                call skin(glass,"Right mirror glass","Silvered mirror")
            end if
        end do
        call group(tub,"Driver compartment")

        rail(:,1) = [281,205,49,-231,-397,-469,-469,-469,-397,-231,49,205,281]
        rail(:,2) = [-261,-269,-280,-265,-201,-99,0,99,201,265,280,269,261]
        rail(:,3) = [679,774,849,863,861,848,844,848,861,863,849,774,679]
        call placement%from_normal(rail(1,:),rail(2,:)-rail(1,:),ok)
        if (.not.ok) error stop "Invalid halo frame"
        call profile%ring(origin,29.0_rk,25.0_rk,frame=placement)
        call path%define(degree=3,counts=13,points=rail)
        call hoop%sweep(profile,path,origin=rail(1,:),transport=minimum_twist,tolerance=0.4_rk)
        call part(hoop,"Titanium halo bow",carbon)
        call vane(body,[-607,-571,-541,-500],[-501,-501,-462,-435], &
            [608,710,802,853],[0,0,0,0],39)
        call part(body,"Halo pillar",carbon)
    end subroutine cockpit

    subroutine engine_cover()
        type(volume_t) :: body
        type(selection_t) :: cowling
        type(frame_t) :: intake
        type(target) :: item

        call fairing(body,[241,294,443,756,1102,1473,1799,1980,2078], &
            [294,358,344,309,247,189,158,150,124],[86,69,67,65,67,78,105,143,169], &
            [644,737,751,675,598,537,475,437,415])
        call part(body, "Gearbox fairing",paint,item=item)
        call cowling%add(item)
        call fairing(body,[317,345,503,894,1232,1612,1858], &
            [133,163,165,123,71,51,19],[630,624,554,501,411,374,341], &
            [1002,1054,1064,915,770,586,465])
        call part(body,"Airbox fairing",paint,item=item)
        call cowling%add(item)
        call vane(body,[442,456,470,510],[1811,1611,1430,1290], &
            [489,679,861,1031],[0,0,0,0],19)
        call part(body,"Engine fin",carbon,item=item)
        call cowling%add(item)
        ! Roll the bellmouth back over the airbox. The two sides have
        ! their own radius laws and end in a 5 mm lip.
        intake%origin = [366,0,919]
        intake%axes = reshape([0,1,0, 0,0,-1, -1,0,0],[3,3])
        call turned(body,intake,[77,96,109,115,119],[0,41,92,122,124], &
            [117,141,148,134,124],[0,41,85,120,124])
        call part(body,"Airbox bellmouth",accent,item=item)
        call cowling%add(item)
        call body%ring([0.0_rk,0.0_rk,53.0_rk],105.0_rk,1.0_rk,9.0_rk,frame=intake)
        call part(body,"Airbox throat",dark,item=item)
        call cowling%add(item)
        call vane(body,[259,257,253,254],[318,320,321,320],[809,889,960,1031],[0,0,0,0],14)
        call part(body,"Airbox divider",carbon,item=item)
        call cowling%add(item)
        intake%origin = [2136,0,336]
        call body%ring(origin,63.0_rk,53.0_rk,155.0_rk,frame=intake)
        call part(body,"Exhaust",alloy,material(rgb=[175,188,198],metallic=0.65_dp,roughness=0.27_dp),item)
        call cowling%add(item)
        call group(cowling,"Power unit enclosure")
    end subroutine engine_cover

    subroutine sidepod(i)
        integer, intent(in) :: i
        integer, parameter :: x(9) = [-390,-381,-301,0,611,954,1312,1549,1667]
        integer, parameter :: inner(9) = [234,236,237,240,214,177,142,118,116]
        integer, parameter :: width(9) = [607,702,789,825,740,588,360,262,203]
        integer, parameter :: bottom(9) = [350,331,217,113,97,76,71,98,117]
        integer, parameter :: top(9) = [517,580,609,623,555,412,363,365,376]
        real(rk), parameter :: cut(6) = [0.52_rk,0.64_rk,0.71_rk,1.08_rk,1.00_rk,0.76_rk]
        real(rk), parameter :: lift(6) = [0.0_rk,0.07_rk,0.38_rk,0.57_rk,0.95_rk,1.0_rk]
        real(rk) :: net(9,4,6,3), t
        type(volume_t) :: body, lower, stripe, shoulder, shell, core, duct_wall(2), passage, roof, inlet, rail
        type(selection_t) :: duct
        integer :: j, k, s
        character(:), allocatable :: label

        s = 2*i-3
        label = trim(side(i)) // " "
        ! The raised inlet rolls into a deep undercut ahead of the waist.
        do k = 1, 6
            do j = 1, 4
                t = real(merge(j-1,4-j,s>0),rk)/3
                net(:,j,k,1) = x + t*[69,70,95,118,123,38,12,0,0]
                net(1,j,k,1) = net(1,j,k,1) - 87*(1-lift(k))
                net(:,j,k,2) = s*(inner + t*(width-inner)*cut(k))
                net(:,j,k,3) = bottom + (top-bottom)*(lift(k)-0.07_rk*t**3)
            end do
        end do
        call body%define(degree=[3,3,3], counts=[9,4,6], points=reshape(net,[216,3]))
        ! Remove the central stream tube. The resulting four walls are
        ! exact restrictions of the same loft. Retain a recessed cooling
        ! core and a narrow vertical splitter at the mouth.
        call body%split(3,0.103_rk,lower,shell)
        call shell%split(3,0.896_rk,core,roof)
        call core%split(2,0.095_rk,duct_wall(1),shell)
        call shell%split(2,0.905_rk,passage,duct_wall(2))
        call passage%split(1,0.171_rk,inlet,shell)
        call shell%split(1,0.205_rk,core,rail)
        call inlet%split(2,0.485_rk,rail,shell)
        call shell%split(2,0.515_rk,stripe,rail)
        call add_panel(duct, label, stripe,"inlet splitter",carbon)
        call add_panel(duct, label, core,"radiator matrix",dark)
        call add_panel(duct, label, lower,"inlet ramp",carbon)
        call add_panel(duct, label, duct_wall(3-i),"inner duct wall",dark)
        call duct_wall(i)%split(3,0.64_rk,lower,shell)
        call shell%split(3,0.715_rk,stripe,shoulder)
        call add_panel(duct, label, lower,"undercut",carbon)
        call add_panel(duct, label, stripe,"pod stripe",accent)
        call add_panel(duct, label, shoulder,"pod shoulder",paint)

        ! Rectangular in parameter space, the aperture inherits the sweep
        ! and downwash of the deck. There is open space between the slats.
        call roof%split(1,0.303_rk,lower,shell)
        call shell%split(1,0.537_rk,core,shoulder)
        call add_panel(duct, label, lower,"cooling lip",paint)
        call add_panel(duct, label, shoulder,"outlet ramp",paint)
        call core%split(2,0.14_rk,rail,shell)
        call add_panel(duct, label, rail,"deck rail A",paint)
        call shell%split(2,0.86_rk,inlet,rail)
        call add_panel(duct, label, rail,"deck rail B",paint)
        call louvers(body,label,duct)
        call vane(body,[-504,-538,-541,-428],[-132,-154,-190,-236], &
            [61,167,297,355],s*[759,824,806,753],17)
        call add_panel(duct, label, body,"turning vane",carbon)
        call group(duct,label // "sidepod")
    end subroutine sidepod


    subroutine add_panel(duct, label, panel, name, finish)
        type(selection_t), intent(inout) :: duct
        character(*), intent(in) :: label
        type(target) :: item
        type(volume_t), intent(in) :: panel
        character(*), intent(in) :: name, finish

        call part(panel,label // name,finish,item=item)
        call duct%add(item)
    end subroutine add_panel

    subroutine louvers(body,label,duct)
        type(volume_t), intent(in) :: body
        character(*), intent(in) :: label
        type(selection_t), intent(inout) :: duct
        type(volume_t) :: blade
        type(target) :: item
        real(rk) :: t, u, v, net(4,7,2,3)
        integer :: i,j,k

        do k = 1, 6
            do j = 1, 7
                v = 0.129_rk + 0.742_rk*(j-1)/6
                do i = 1, 4
                    t = real(i-1,rk)/3
                    u = 0.303_rk + 0.039_rk*(k-1) + 0.019_rk*t
                    net(i,j,1,:) = body%evaluate([u,v,1.0_rk])
                    net(i,j,1,3) = net(i,j,1,3) + 11*t - 12
                    net(i,j,2,:) = net(i,j,1,:) + [0,0,7]
                end do
            end do
            call blade%define(degree=[3,3,1], counts=[4,7,2], points=reshape(net,[56,3]))
            call part(blade,numbered(label // "extractor blade",k),paint,item=item)
            call duct%add(item)
        end do
    end subroutine louvers

    ! The upright lies just inside the rim. The track and tyre widths
    ! differ by axle. Each pair of wishbones shares two pickup stations
    ! derived from the inboard edge of the corresponding wheel.
    subroutine suspension(i)
        integer, intent(in) :: i
        integer :: s, j, x, y, upper(3), lower(3)
        character(:), allocatable :: label
        type(selection_t) :: arms(2)
        type(volume_t) :: upright
        type(target) :: item

        s = 2*i-3
        do j = 1, 2
            x = axle(j)
            y = s*(half_track(j)-tyre_half(j)+upright_offset)
            label = trim(side(i)) // trim(merge(" front"," rear ",j==1)) // " "
            lower = [x-12,y,254]
            upper = [x+14,y,466]
            call vane(upright,x+[-46,-59,-62,-43,-21],x+[17,32,151,35,42], &
                [219,285,359,418,498],[y,y,y,y,y],46)
            call part(upright,label // "upright",carbon,item=item)
            call arms(j)%add(item)
            call wishbone([x-231,87*s,279],lower,label // "lower front leg",arms(j))
            call wishbone([x+220,97*s,241],lower,label // "lower aft leg",arms(j))
            call wishbone([x-153,68*s,345],upper,label // "upper front leg",arms(j))
            call wishbone([x+224,79*s,382],upper,label // "upper aft leg",arms(j))
            call strut([x-57,66*s,381],[x-31,y,286],14,label // "pushrod",carbon,arms(j))
            call strut([x+127,104*s,339],[x+69,y,359],12,label // "track rod",alloy,arms(j))
            if (j==2) call strut([x,s*109,rolling_radius],[x,y,rolling_radius],21,label // "half shaft",carbon,arms(j))
            call group(arms(j),label // "suspension")
        end do
    end subroutine suspension

    ! Taper the section between a wide chassis attachment and the joint.
    ! Reverse the left arm to keep the span axis increasing on both sides.
    subroutine wishbone(root,tip,label,arms)
        integer, intent(in) :: root(3), tip(3)
        character(*), intent(in) :: label
        type(selection_t), intent(inout) :: arms
        type(volume_t) :: body
        type(target) :: item
        integer :: chord(2), a(3), b(3)

        if (root(2)<tip(2)) then
            a = root
            b = tip
            chord = [85,51]
        else
            a = tip
            b = root
            chord = [51,85]
        end if
        call wing(body,[a(1),b(1)]-chord/3,[a(2),b(2)],[a(3),b(3)],chord,[0,0],24)
        call part(body,label,carbon,item=item)
        call arms%add(item)
    end subroutine wishbone

    ! Revolve the material between two meridians, measured in a local
    ! plane. For wheels, the local positive Z direction points outboard.
    subroutine turned(body,hub,r1,q1,r2,q2)
        type(volume_t), intent(out) :: body
        type(frame_t), intent(in) :: hub
        integer, intent(in) :: r1(:),q1(:),r2(:),q2(:)
        type(surface_t) :: profile
        real(rk) :: net(2*size(r1),3)

        net(:,1) = [r1,r2]
        net(:,2) = 0
        net(:,3) = [q1,q2]
        call profile%define(degree=[3,1],counts=[size(r1),2],points=net)
        call body%revolve(profile,pivot=origin,axis=[0.0_rk,0.0_rk,1.0_rk],angle=2*pi)
        call body%transform(linear=hub%axes,offset=hub%origin)
    end subroutine turned

    subroutine slick(hub,h,label,first,assembly)
        type(frame_t), intent(in) :: hub
        integer, intent(in) :: h
        character(*), intent(in) :: label
        logical, intent(in) :: first
        type(selection_t), intent(inout) :: assembly
        type(target) :: item
        type(volume_t) :: carcass, tread, sidewall, band, bead
        integer :: r(12), q(12)

        ! The shoulder transitions from an 11 mm sidewall to 14 mm
        ! beneath the contact patch. The ID band is part of the torus.
        r = [229,244,293,343,362,362,362,362,343,293,244,229]
        q = [-h+18,-h,-h-3,-h,-h+16,-h+49,h-49,h-16,h,h+3,h,h-18]
        call turned(carcass,hub,r-[0,0,2,7,12,14,14,12,7,2,0,0], &
            q+[19,15,11,8,3,0,0,-3,-8,-11,-15,-19],r,q)
        call carcass%split(1,0.843_rk,tread,sidewall)
        call sidewall%split(1,0.886_rk,band,bead)
        if (first) then
            call part(tread,label // "slick",rubber,material(rgb=[48,50,56],roughness=0.82_dp),item)
        else
            call part(tread,label // "slick",rubber,item=item)
        end if
        call assembly%add(item)
        call part(band,label // "compound band",accent,item=item)
        call assembly%add(item)
        call part(bead,label // "bead",rubber,item=item)
        call assembly%add(item)
    end subroutine slick

    subroutine wheel(i,j)
        integer, intent(in) :: i,j
        integer :: k, s, h, b, m, n, mount, bore(10), q(10)
        character(:), allocatable :: label
        type(volume_t) :: body
        type(frame_t) :: hub
        type(selection_t) :: assembly
        type(target) :: item
        real(rk) :: a, radial(3), sweep(3), spoke(4,2,2,3)

        s = 2*i-3
        h = tyre_half(j)
        label = trim(side(i)) // trim(merge(" front"," rear ",j==1)) // " "
        hub%origin = [axle(j),s*half_track(j),rolling_radius]
        hub%axes = reshape([1,0,0,0,0,-s,0,s,0],[3,3])
        call slick(hub,h,label,i==1 .and. j==1,assembly)

        ! Recess the barrel under the bead shelves. The axle and centre
        ! nut clamp a separate wheel centre and hat to the bearing stack.
        q = [-h+14,-h+25,-h+42,-h+55,-h+63,h-63,h-55,h-42,h-25,h-14]
        bore = [219,219,219,218,206,206,218,219,219,219]
        call turned(body,hub,bore,q,bore+10,q)
        call part(body,label // "drop centre rim",carbon,item=item)
        call assembly%add(item)
        call ring(assembly, hub, label, "Inner flange",carbon,238,219,-h+9,9)
        call ring(assembly, hub, label, "Outer flange",alloy,238,219,h-18,9)
        call ring(assembly, hub, label, "Axle",alloy,27,19,-h+upright_offset,2*h-upright_offset+7)
        call ring(assembly, hub, label, "Bearing housing",carbon,55,27,-h+upright_offset+23,h-upright_offset-45)
        call ring(assembly, hub, label, "Disc hat",carbon,87,27,-22,33)
        call ring(assembly, hub, label, "Carbon rotor",dark,161,87,-22,35)
        ! The two cheeks leave 1 mm to each face of the rotor and the
        ! bridge clears its rim by 4 mm. The mounting lug runs back to
        ! the upright, on the inboard side of the disc.
        mount = -h+upright_offset+21
        call pad(assembly, hub, label, s, [55,mount,-25],[110,-41-mount,50],"mount",carbon)
        call pad(assembly, hub, label, s, [118,-41,-42],[73,18,84],"inner cheek",paint)
        call pad(assembly, hub, label, s, [118,14,-42],[73,18,84],"outer cheek",paint)
        call pad(assembly, hub, label, s, [165,-23,-42],[26,37,84],"bridge",paint)
        call ring(assembly, hub, label, "Wheel centre",carbon,67,27,11,h-23)
        call ring(assembly, hub, label, "Drive washer",alloy,59,27,h-12,6)
        call ring(assembly, hub, label, "Centre lock",paint,45,27,h-6,13)
        ! A shallow dished wheel with eight swept spokes.
        do k = 1, 8
            a = k*pi/4
            radial = [cos(a),0.0_rk,sin(a)]
            sweep = [-sin(a),0.0_rk,cos(a)]
            do m = 1, 2
                do n = 1, 2
                    b = (3-2*n)*s
                    spoke(1,n,m,:) = hub%origin + 56*radial + b*21*sweep + (h-78+30*m)*hub%axes(:,3)
                    spoke(2,n,m,:) = hub%origin + 99*radial + (b*26+10)*sweep + (h-79+30*m)*hub%axes(:,3)
                    spoke(3,n,m,:) = hub%origin + 164*radial + (b*12+31)*sweep + (h-61+30*m)*hub%axes(:,3)
                    spoke(4,n,m,:) = hub%origin + 217*radial + (b*14+38)*sweep + (h-67+30*m)*hub%axes(:,3)
                end do
            end do
            call body%define(counts=[4,2,2],points=reshape(spoke,[16,3]))
            call part(body,numbered(label // "spoke",k),alloy,item=item)
            call assembly%add(item)
        end do
        call group(assembly,label // "wheel")
    end subroutine wheel

    subroutine pad(assembly, hub, label, s, offset, lengths, name, finish)
        type(selection_t), intent(inout) :: assembly
        type(frame_t), intent(in) :: hub
        character(*), intent(in) :: label
        integer, intent(in) :: s
        type(target) :: item
        integer, intent(in) :: offset(3), lengths(3)
        character(*), intent(in) :: name, finish
        integer :: pos(3)

        pos = offset
        if (s<0) pos(2) = -offset(2)-lengths(2)
        call beam(hub%origin+pos,real(lengths,rk),label // "caliper " // name,finish,item=item)
        call assembly%add(item)
    end subroutine pad

    subroutine ring(assembly, hub, label, name, finish, outer, inner, first, depth)
        type(selection_t), intent(inout) :: assembly
        type(frame_t), intent(in) :: hub
        character(*), intent(in) :: label
        type(target) :: item
        type(volume_t) :: body
        character(*), intent(in) :: name, finish
        integer, intent(in) :: outer, inner, first, depth

        call body%ring([0.0_rk,0.0_rk,real(first,rk)],real(outer,rk),real(inner,rk),real(depth,rk),frame=hub)
        call part(body,label // name,finish,item=item)
        call assembly%add(item)
    end subroutine ring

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

end program example_formula
