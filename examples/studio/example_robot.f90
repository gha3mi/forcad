!> Articulated arm with base yaw, three pitch joints, tool roll and parallel jaws. Dimensions in mm.
program example_robot
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use forcad_core, only: diagnostic, rk, surface_t => surface, volume_t => volume, connection_t => connection, model, &
        frame_t => frame
    use forcad_render, only: material, light_t => light
    use forcad_studio, only: application, document_t => document, selection_t => selection, target
    implicit none(type, external)

    ! All lengths are in millimetres.
    real(rk), parameter :: pi = acos(-1.0_rk), z_axis(3) = [0, 0, 1]
    character(*), parameter :: paint = "Signal orange", seal = "Graphite", metal = "Satin nickel", dark = "Gunmetal"
    integer, parameter :: height = 190, upper = 348, lower = 420, station(0:3) = [0,0,upper,upper+lower]
    character(8), parameter :: angles(3) = ["Shoulder","Elbow   ","Wrist   "]
    integer, parameter :: tool_y = -59, shoulder_pin = 30, elbow_pin = 26, wrist_pin = 15
    real(rk), parameter :: radial_play = 0.1_rk
    type :: linkage
        type(model) :: design
        integer :: count = 0, joint = 0
        logical :: roll = .false.
        character(40) :: names(160)
        character(16) :: finishes(160)
    end type linkage

    character(*), parameter :: output = "build/robot.fcad"
    real(dp), parameter :: camera_eye(3) = [0.48_dp, -1.0_dp, 0.37_dp], vertical(3) = [0, 0, 1]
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

    call build_robot()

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

    subroutine build_robot()
        type(linkage) :: arm
        type(frame_t) :: datum
        type(selection_t) :: output, members
        character(24), parameter :: labels(0:3) = [character(24) :: "Shoulder yoke", "Upper arm", "Forearm", "Wrist and gripper"]
        integer :: i, j, last(-1:3)

        call pedestal()
        call arm%design%set_parameter("Shoulder", "114 deg")
        call arm%design%set_parameter("Elbow", "-123 deg")
        call arm%design%set_parameter("Wrist", "-52 deg")
        call arm%design%set_parameter("JawGap", "62 mm")
        call arm%design%set_parameter("BaseYaw", "0 deg")
        call arm%design%set_parameter("ToolRoll", "0 deg")
        call arm%design%set_frame("Pedestal", datum)
        last(-1) = 0
        call shoulder_yoke(arm)
        last(0) = arm%count
        arm%joint = 1
        call upper_arm(arm)
        last(1) = arm%count
        arm%joint = 2
        call forearm(arm)
        last(2) = arm%count
        arm%joint = 3
        call gripper(arm)
        last(3) = arm%count
        call project%add(arm%design, arm%names(:arm%count), output)
        call check(project%err)
        do j = 0, 3
            call members%clear()
            do i = last(j-1)+1, last(j)
                call project%assign_material(output%at(i), trim(arm%finishes(i)))
                call check(project%err)
                call members%add(output%at(i))
            end do
            call group(members, trim(labels(j)))
        end do
    end subroutine build_robot

    ! Build each link along X in the straight pose. Fold the chain from the
    ! tool back to the shoulder. Use the fixed pedestal frame for all pivots
    ! since the default frame would follow each moving part.
    subroutine mount(arm, blank, label, finish, jaw)
        type(linkage), intent(inout) :: arm
        type(volume_t), intent(in) :: blank
        character(*), intent(in) :: label, finish
        integer, optional, intent(in) :: jaw
        type(volume_t) :: body
        character(:), allocatable :: source, output
        character(12) :: shift(3)
        integer :: i

        body = blank
        if (arm%joint>0) call body%transform(offset=real([station(arm%joint),0,height],rk))
        source = label // " blank"
        call arm%design%add_snapshot(source, body)
        if (present(jaw)) then
            shift = "0 mm"
            shift(3) = merge("JawGap / 2 ", "-JawGap / 2", jaw>0)
            output = label // " slide"
            call arm%design%move(output, source, shift)
            source = output
        end if
        if (arm%roll) then
            output = label // " roll"
            call arm%design%rotate(output, source, [1,0,0], "ToolRoll", &
                pivot=[station(3),tool_y,height], frame_name="Pedestal")
            source = output
        end if
        do i = arm%joint, 1, -1
            output = label // " at " // trim(angles(i))
            call arm%design%rotate(output, source, [0,-1,0], trim(angles(i)), &
                pivot=[station(i),0,height], frame_name="Pedestal")
            source = output
        end do
        call arm%design%rotate(label, source, z_axis, "BaseYaw", frame_name="Pedestal")
        call check(arm%design%err)
        arm%count = arm%count + 1
        arm%names(arm%count) = label
        arm%finishes(arm%count) = finish
    end subroutine mount

    ! Turn a sequence of radius changes around the local spindle. The two
    ! rows of the meridian run along the spindle at bore and outer radii.
    function turned(x, radius, bore) result(body)
        integer, intent(in) :: x(:), radius(:), bore
        type(volume_t) :: body
        type(surface_t) :: meridian
        real(rk) :: p(2*size(x),3)
        integer :: n

        n = size(x)
        p(:n,1) = bore
        p(n+1:,1) = radius
        p(:,2) = 0
        p(:,3) = [x,x]
        call meridian%define(counts=[n,2], degree=[min(n-1,2),1], points=p)
        call body%revolve(meridian, pivot=0*z_axis, axis=z_axis, angle=2*pi)
    end function turned

    function spindle(y, z, x, radius, bore) result(body)
        integer, intent(in) :: y, z, x(:), radius(:), bore
        type(volume_t) :: body

        body = turned(x, radius, bore)
        call body%transform(angles=pi/2*[0,1,0], offset=real([0,y,z],rk))
    end function spindle

    function cap(x, z, y, radius, depth, bore, play) result(body)
        integer, intent(in) :: x, z, y, radius, depth, bore
        real(rk), optional, intent(in) :: play
        type(volume_t) :: body
        real(rk) :: inner

        inner = bore
        if (present(play)) inner = inner + play
        call body%ring(0*z_axis, real(radius,rk), inner, real(depth,rk))
        call body%transform(angles=pi/2*[1,0,0], offset=real([x,y,z],rk))
    end function cap

    ! The eye has a cylindrical through bore and a flat mounting face.
    ! Eight 45-degree rational arcs form the bore. On the attachment side
    ! replace four outer arcs with straight edges, leaving the hole intact.
    function eye(x, y, z, depth, bore, radius, reach, angle) result(body)
        integer, intent(in) :: x, y, z, depth, bore, radius, reach
        real(rk), intent(in) :: angle
        type(volume_t) :: body
        real(rk), parameter :: line(4) = [0,0,1,1]
        real(rk) :: knots(20), p(68,3), weights(68), a, w, direction(2)
        integer :: i, j, k

        knots(1:3) = 0
        knots(18:20) = 1
        do i = 1, 7
            knots(2*i+2:2*i+3) = real(i,rk)/8
        end do
        do k = 0, 1
            do i = 0, 16
                j = 34*k+i+1
                a = mod(i,16)*pi/8
                w = merge(1.0_rk,cos(pi/8),mod(i,2)==0)
                direction = [cos(a),sin(a)]/w
                p(j,:) = [radius*direction,real(k*depth,rk)]
                weights(j) = w
                if (i<4 .or. i>12) then
                    p(j,1) = reach*min(1.0_rk,real(abs(i-8)-4,rk)/2)
                    p(j,2) = radius*sign(min(1.0_rk,real(min(i,16-i),rk)/2),sin(a))
                    weights(j) = 1
                end if
                p(j+17,:) = [bore*direction,real(k*depth,rk)]
                weights(j+17) = w
            end do
        end do
        call body%define(knots_u=knots, knots_v=line, knots_w=line, points=p, weights=weights)
        call body%transform(angles=pi/2*[1,0,0])
        call body%transform(angles=angle*[0,1,0], offset=real([x,y,z],rk))
    end function eye

    ! Rounded rectangular cross sections with flat lands for access covers.
    ! X and Z describe the spine, w and h are half dimensions at each station.
    function casting(x, y, z, w, h) result(body)
        integer, intent(in) :: x(:), y, z(:), w(:), h(:)
        type(volume_t) :: body
        real(rk), parameter :: edge(6) = [-1.0_rk,-0.83_rk,-0.65_rk,0.65_rk,0.83_rk,1.0_rk]
        real(rk) :: p(size(x),6,6,3), scale
        integer :: i, j, n

        n = size(x)
        do j = 1, 6
            do i = 1, 6
                scale = 1
                if ((i==1 .or. i==6) .and. (j==1 .or. j==6)) scale = 0.95_rk
                p(:,i,j,1) = x
                p(:,i,j,2) = y + scale*w*edge(i)
                p(:,i,j,3) = z + scale*h*edge(j)
            end do
        end do
        call body%define(degree=[min(n-1,3),2,2], counts=[n,6,6], points=reshape(p,[36*n,3]))
    end function casting

    subroutine pedestal()
        type(volume_t) :: body
        type(connection_t) :: joints(2)
        type(selection_t) :: foot, race
        type(target) :: item
        real(rk) :: a, center(3)
        integer :: i

        call part(turned([0,5,16,19],[139,144,144,139],24), "Mounting flange", dark, &
            material(rgb=[78,94,113], metallic=0.56_dp, roughness=0.34_dp), item)
        call foot%add(item)
        call part(turned([19,22,44,49],[117,113,109,104],24), "Plinth", paint, &
            material(rgb=[255,106,17], metallic=0.20_dp, roughness=0.26_dp, clearcoat=0.54_dp), item)
        call foot%add(item)
        do i = 1, 10
            a = 2*pi*i/10
            center = 128*[cos(a),sin(a),0.0_rk] + 19*z_axis
            call body%ring(center, 8.5_rk, 3.8_rk, 7.0_rk)
            if (i==1) then
                call part(body, "Anchor 1", metal, material(rgb=[188,204,217], metallic=0.68_dp, roughness=0.28_dp), item)
            else
                call part(body, numbered("Anchor",i), metal, item=item)
            end if
            call foot%add(item)
        end do
        call body%ring(49*z_axis, 65.0_rk, 47.0_rk+radial_play, 28.0_rk)
        call part(body, "Yaw bushing", metal, item=item)
        call foot%add(item)
        call group(foot, "Bolted base")

        ! Identical annular cross sections meet at the two bearing interfaces.
        call body%ring(49*z_axis, 104.0_rk, 65.0_rk, 9.0_rk)
        call part(body, "Fixed race", metal, item=item)
        call race%add(item)
        call body%ring(58*z_axis, 104.0_rk, 65.0_rk, 12.0_rk)
        call part(body, "Bearing cage", seal, material(rgb=[41,52,67], metallic=0.22_dp, roughness=0.43_dp), item)
        call race%add(item)
        call body%ring(70*z_axis, 104.0_rk, 65.0_rk, 7.0_rk)
        call part(body, "Rotating race", metal, item=item)
        call race%add(item)
        do i = 1, 2
            call joints(i)%define(i, 6, i+1, 5)
        end do
        call group(race, "Slew bearing", joints, [72,5,2])

    end subroutine pedestal

    subroutine shoulder_yoke(arm)
        type(linkage), intent(inout) :: arm
        type(volume_t) :: body
        real(rk) :: a
        integer :: i

        call mount(arm, turned([49,77],[47,47],16), "Yaw spindle", dark)
        call mount(arm, turned([77,82,98,108],[109,113,113,110],16), "Turntable", paint)
        ! Opposed bushes support the hollow drive shaft. The 80 mm arm
        ! journal runs inside an 84 mm fork, with a washer on each side.
        body = eye(0,-18,height,62,38,69,height-108,pi/2)
        call mount(arm, body, "Drive cheek", paint)
        body = eye(0,88,height,22,38,55,height-108,pi/2)
        call mount(arm, body, "Outboard cheek", paint)
        call mount(arm, cap(0,height,-18,38,62,shoulder_pin,radial_play), "Drive bushing", metal)
        call mount(arm, cap(0,height,88,38,22,shoulder_pin,radial_play), "Outboard bushing", metal)
        call mount(arm, cap(0,height,66,47,2,shoulder_pin,radial_play), "Rear thrust washer", dark)
        call mount(arm, cap(0,height,-16,47,2,shoulder_pin,radial_play), "Front thrust washer", dark)
        call mount(arm, cap(0,height,-80,57,9,shoulder_pin,radial_play), "Shoulder collar", dark)
        call mount(arm, cap(0,height,-89,48,5,12), "Shoulder retaining ring", metal)
        body = turned([94,102,107,109],[39,39,35,27],2)
        call body%transform(angles=pi/2*[1,0,0], offset=height*z_axis)
        call mount(arm, body, "Shoulder encoder", seal)
        call mount(arm, cap(0,height,-109,20,3,2), "Shoulder badge", paint)
        do i = 1, 8
            a = 2*pi*i/8
            body = cap(nint(43*cos(a)),height+nint(43*sin(a)),-94,4,3,1)
            call mount(arm, body, numbered("Shoulder screw",i), dark)
        end do
    end subroutine shoulder_yoke

    subroutine upper_arm(arm)
        type(linkage), intent(inout) :: arm
        type(volume_t) :: body
        integer :: i, s

        call mount(arm, cap(0,0,88,shoulder_pin,177,12), "Shoulder shaft", metal)
        call mount(arm, cap(0,0,93,42,5,12), "Shoulder flange", dark)
        body = eye(0,64,0,80,shoulder_pin,69,69,0.0_rk)
        call mount(arm, body, "Shoulder journal", paint)
        body = eye(upper,64,0,80,33,59,59,pi)
        call mount(arm, body, "Elbow journal", paint)
        call mount(arm, cap(upper,0,64,33,80,elbow_pin,radial_play), "Elbow bushing", metal)
        call mount(arm, cap(upper,0,66,43,2,elbow_pin,radial_play), "Elbow thrust washer", dark)
        ! Two curved rails flare into the circular journals. The open space
        ! between the rails carries the line to the distal motor.
        do i = 1, 2
            s = 2*i-3
            body = casting([69,87,137,231,272,upper-59],24,s*[39,38,43,40,36,36], &
                [39,40,38,34,37,39],[23,21,16,15,18,21])
            call mount(arm, body, numbered("Upper arm rib",i), paint)
            body = casting([94,102,146,209,249,258],-13,s*[36,37,40,40,35,34], &
                [3,5,4,3,3,2],[3,7,7,7,7,4])
            call mount(arm, body, numbered("Wear strip",i), dark)
            call mount(arm, cap(107,37*s,-17,4,2,1), numbered("Lower strip bolt",i), metal)
            call mount(arm, cap(243,36*s,-15,4,2,1), numbered("Upper strip bolt",i), metal)
        end do
        body = spindle(24,0,[69,83,112],[14,14,12],4)
        call mount(arm, body, "Feed sleeve", dark)
        body = spindle(24,0,[131,246],[9,9],4)
        call mount(arm, body, "Elbow feed", metal)
        body = spindle(24,0,[246,263,289],[12,14,14],4)
        call mount(arm, body, "Return sleeve", dark)
        body = spindle(24,0,[112,115,128,131],[13,15,15,13],4)
        call mount(arm, body, "Sleeve clamp", metal)
        call mount(arm, cap(upper,0,-16,48,6,elbow_pin,radial_play), "Elbow seal", dark)
    end subroutine upper_arm

    subroutine forearm(arm)
        type(linkage), intent(inout) :: arm
        type(volume_t) :: body
        integer :: i
        real(rk) :: a

        call mount(arm, cap(0,0,66,elbow_pin,162,9), "Elbow shaft", metal)
        call mount(arm, cap(0,0,75,47,9,9), "Elbow backplate", dark)
        body = eye(0,-22,0,74,elbow_pin,60,60,0.0_rk)
        call mount(arm, body, "Elbow reducer", paint)
        call mount(arm, cap(0,0,-96,51,7,2), "Elbow rim", dark)
        call mount(arm, cap(0,0,-103,46,5,2), "Elbow retainer", metal)
        body = turned([108,116,122,124],[35,35,31,24],2)
        call body%transform(angles=pi/2*[1,0,0])
        call mount(arm, body, "Elbow encoder", seal)
        call mount(arm, cap(0,0,-124,17,3,2), "Elbow badge", paint)
        do i = 1, 8
            a = 2*pi*i/8
            body = cap(nint(40*cos(a)),nint(40*sin(a)),-108,4,3,1)
            call mount(arm, body, numbered("Elbow screw",i), dark)
        end do

        body = casting([60,74,120,190,220,225],-59,[0,0,1,3,4,4],[36,36,36,36,36,34],[53,57,51,39,39,35])
        call mount(arm, body, "Drive housing", paint)
        body = casting([66,71,109,170,207,212],-95,[2,2,2,2,2,2],[1,3,3,3,3,1],[21,30,30,20,19,14])
        call mount(arm, body, "Service hatch", dark)
        do i = 1, 6
            body = casting([71,79,85]+13*i,-99,[17,1,-12],[2,2,2],[4,6,4])
            call mount(arm, body, numbered("Vent",i), seal)
        end do
        call mount(arm, cap(190,2,-98,7,3,1), "Hatch latch", paint)
        call mount(arm, cap(190,2,-101,4,2,1), "Hatch screw", seal)
        body = spindle(tool_y,4,[225,231,238,244],[37,40,40,37],29)
        call mount(arm, body, "Forearm union", seal)
        body = spindle(tool_y,4,[244,247,252],[40,42,42],29)
        call mount(arm, body, "Drive flange", dark)
        body = spindle(tool_y,4,[252,260,307,318],[36,36,33,33],29)
        call mount(arm, body, "Torque tube", metal)
        body = spindle(tool_y,4,[318,324],[38,38],29)
        call mount(arm, body, "Wrist flange", dark)
        body = spindle(tool_y,4,[324,330,337],[34,36,36],29)
        call mount(arm, body, "Wrist union", seal)
        body = casting([337,344,369,377],tool_y,[4,4,1,0],[35,37,37,37],[36,40,42,43])
        call mount(arm, body, "Wrist carrier", paint)

        ! Flexible power conduit arches over the rotating tube.
        body = casting([147,163,187,309,342,350,361],tool_y,[40,81,91,88,79,67,32], &
            [9,9,9,9,9,9,9],[15,11,9,9,9,11,15])
        call mount(arm, body, "Tool conduit", dark)
        body = casting([139,160,169],tool_y,[44,47,43],[13,13,13],[5,11,7])
        call mount(arm, body, "Tool gland", dark)
        body = casting([346,359,373],tool_y,[39,43,38],[13,13,13],[6,10,7])
        call mount(arm, body, "Wrist gland", dark)
        ! A through axle traverses two 15 mm ears and a 40 mm rotor.
        ! The ears leave a 44 mm opening for the rotor and thrust washers.
        body = eye(lower,-22,0,15,20,43,43,pi)
        call mount(arm, body, "Inner wrist ear", paint)
        body = eye(lower,-81,0,15,20,43,43,pi)
        call mount(arm, body, "Outer wrist ear", paint)
        call mount(arm, cap(lower,0,-22,20,15,wrist_pin,radial_play), "Inner wrist bush", metal)
        call mount(arm, cap(lower,0,-81,20,15,wrist_pin,radial_play), "Outer wrist bush", metal)
        call mount(arm, cap(lower,0,-37,28,2,wrist_pin,radial_play), "Inner pitch washer", dark)
        call mount(arm, cap(lower,0,-79,28,2,wrist_pin,radial_play), "Outer pitch washer", dark)
        call mount(arm, cap(lower,0,-96,35,7,wrist_pin,radial_play), "Wrist retainer", dark)
        call mount(arm, cap(lower,0,-103,28,5,wrist_pin,radial_play), "Wrist bearing", metal)
    end subroutine forearm

    subroutine gripper(arm)
        type(linkage), intent(inout) :: arm
        type(volume_t) :: body
        integer :: i, s

        call mount(arm, cap(0,0,-22,wrist_pin,86,6), "Pitch shaft", metal)
        call mount(arm, cap(0,0,-17,24,5,6), "Pitch flange", dark)
        body = eye(0,-39,0,40,wrist_pin,35,35,0.0_rk)
        call mount(arm, body, "Pitch rotor", paint)
        call mount(arm, cap(0,0,-108,22,6,2), "Pitch motor", seal)
        call mount(arm, cap(0,0,-114,12,3,2), "Pitch badge", paint)
        body = spindle(tool_y,0,[35,56,63],[19,19,20],6)
        call mount(arm, body, "Wrist neck", paint)
        body = spindle(tool_y,0,[63,72,75],[20,30,30],6)
        call mount(arm, body, "Roll adapter", paint)
        body = spindle(tool_y,0,[75,81,103,109],[31,34,34,31],25)
        call mount(arm, body, "Tool chuck", seal)
        call body%ring(0*z_axis, 25.0_rk, 19.0_rk+radial_play, 34.0_rk)
        call body%transform(angles=pi/2*[0,1,0], offset=real([75,tool_y,0],rk))
        call mount(arm, body, "Roll bushing", metal)

        arm%roll = .true.
        body = spindle(tool_y,0,[75,109],[19,19],6)
        call mount(arm, body, "Roll shaft", metal)
        body = spindle(tool_y,0,[109,116,123],[32,38,38],6)
        call mount(arm, body, "Quick release", metal)
        body = casting([123,127,162,165],tool_y,[0,0,0,0],[28,31,31,30],[48,61,65,65])
        call mount(arm, body, "Pneumatic slide", dark)
        ! A T rail retains both carriages. Stops at +/-61 allow a jaw gap
        ! of 0 to 66 mm with the complete 28 mm carriage length engaged.
        call mount(arm, block([165,-8,-61],[173,8,61]), "Guide stem", dark)
        call mount(arm, block([173,-14,-61],[178,14,61]), "Guide rail", metal)
        do i = 1, 2
            s = 2*i-3
            call mount(arm, cap(145,39*s,-89,7,3,2), numbered("Slide screw",i), metal)
            body = block([165,-23,63*s-2],[178,23,63*s+2])
            call mount(arm, body, numbered("Travel stop",i), dark)
            call carriage(arm,i,s)
        end do
    end subroutine gripper

    ! Tool-local corner coordinates in mm, with optional running clearance
    ! on the faces that slide against the guide.
    function block(low, high, inset) result(body)
        integer, intent(in) :: low(3), high(3)
        integer, optional, intent(in) :: inset(6)
        type(volume_t) :: body
        type(frame_t) :: placement
        real(rk) :: corner(3), far(3)

        corner = low
        far = high
        if (present(inset)) then
            corner = corner + radial_play*inset(:3)
            far = far - radial_play*inset(4:)
        end if
        placement%origin = corner + [0,tool_y,0]
        call body%box(far-corner, [2,2,2], frame=placement)
    end function block

    subroutine carriage(arm,i,s)
        type(linkage), intent(inout) :: arm
        integer, intent(in) :: i, s
        integer :: bottom, top
        type(volume_t) :: body

        bottom = 14*s-14
        top = 14*s+14
        body = block([178,-23,bottom],[193,23,top],[1,0,0,0,0,0])
        call mount(arm, body, numbered("Slider",i), paint, s)
        body = block([165,-23,bottom],[178,-14,top],[1,0,0,-1,1,0])
        call mount(arm, body, numbered("Front slide cheek",i), paint, s)
        body = block([165,14,bottom],[178,23,top],[1,1,0,-1,0,0])
        call mount(arm, body, numbered("Rear slide cheek",i), paint, s)
        body = block([165,-14,bottom],[173,-8,top],[1,-1,0,1,1,0])
        call mount(arm, body, numbered("Front gib",i), metal, s)
        body = block([165,8,bottom],[173,14,top],[1,1,0,1,-1,0])
        call mount(arm, body, numbered("Rear gib",i), metal, s)

        body = casting([193,210,218,227,234,242],tool_y,s*[15,24,24,16,12,12], &
            [17,17,15,13,13,12],[12,12,11,8,7,6])
        call mount(arm, body, numbered("Finger",i), metal, s)
        body = block([242,-12,12*s-6],[276,12,12*s+6])
        call mount(arm, body, numbered("Jaw",i), metal, s)
        body = block([242,-13,3*s-3],[276,13,3*s+3])
        call mount(arm, body, numbered("Grip pad",i), seal, s)
        call mount(arm, cap(206,19*s,-75,6,3,2), numbered("Finger screw",i), dark, s)
    end subroutine carriage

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

end program example_robot
