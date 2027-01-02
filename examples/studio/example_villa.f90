!> Courtyard house with a cantilevered upper floor and adjustable timber shutters.
program example_villa
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use forcad_core, only: diagnostic, rk, model, surface_t => surface, volume_t => volume, frame_t => frame, &
        connection_t => connection
    use forcad_render, only: material, light_t => light, light_rectangle
    use forcad_studio, only: application, document_t => document, selection_t => selection, target
    implicit none(type, external)

    ! All lengths are in millimetres.
    real(rk), parameter :: pi = acos(-1.0_rk), z_axis(3) = [0, 0, 1]
    character(*), parameter :: white = "Lime render", wood = "Western cedar", steel = "Bronze frame"
    character(*), parameter :: glass = "Clear glass", stone = "Basalt", floor_finish = "Travertine"

    character(*), parameter :: output = "build/villa.fcad"
    real(dp), parameter :: camera_eye(3) = [0.64_dp, -1.0_dp, 0.42_dp], vertical(3) = [0, 0, 1]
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

    call build_villa()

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

    subroutine build_villa()
        call garden()
        call envelope()
        call terrace()
        call interiors()
        call screens()
    end subroutine build_villa

    subroutine garden()
        type(volume_t) :: tree
        type(surface_t) :: profile
        type(target) :: item
        type(selection_t) :: planting
        real(rk) :: meridian(12,3), x, y, height
        integer :: i
        integer, parameter :: centers(2,7) = reshape([-10250,-4200,-10500,-2310,-10100,1400,-10250,5140, &
            10400,0,10500,2800,10300,5300], [2,7])

        ! The pool and surround share a base. Leave a real opening through the
        ! terrace and landscape for the tank rather than stacking water over turf.
        call beam([-11500,-8700,-1900]*1.0_rk,[23000,16200,280]*1.0_rk,"Raft",stone, &
            material(rgb=[61,74,79],roughness=0.86_dp))
        call beam([-11500,-4600,-1620]*1.0_rk,[23000,12100,1040]*1.0_rk,"Rear fill",stone)
        call beam([-11500,-4600,-580]*1.0_rk,[23000,12100,200]*1.0_rk,"Rear garden","Sage", &
            material(rgb=[97,138,88],roughness=0.89_dp))
        call beam([-11500,-8700,-1620]*1.0_rk,[23000,500,1040]*1.0_rk,"Pool verge fill",stone)
        call beam([-11500,-8700,-580]*1.0_rk,[23000,500,200]*1.0_rk,"Pool verge","Sage")
        call beam([-11500,-8200,-1620]*1.0_rk,[2000,3600,1040]*1.0_rk,"West garden fill",stone)
        call beam([-11500,-8200,-580]*1.0_rk,[2000,3600,200]*1.0_rk,"West garden","Sage")
        call beam([3800,-8200,-1620]*1.0_rk,[7700,3600,1040]*1.0_rk,"Approach fill",stone)
        call beam([3800,-8200,-580]*1.0_rk,[7700,3600,200]*1.0_rk,"Approach","Sage")
        call beam([-9500,-4600,-380]*1.0_rk,[19000,11400,380]*1.0_rk,"Terrace",floor_finish, &
            material(rgb=[209,194,163],roughness=0.72_dp))
        call project%set_texture(floor_finish,field="0.88+0.12*noise(35*u,18*v)",pixels=256)
        call check(project%err)
        ! Recessed water surface with stone coping on the three garden edges.
        call beam([-9500,-8200,-1620]*1.0_rk,[13300,3600,200]*1.0_rk,"Pool floor",stone)
        call beam([-9300,-8000,-1420]*1.0_rk,[12900,3200,1325]*1.0_rk,"Pool","Turquoise water", &
            material(rgb=[37,183,193],roughness=0.1_dp,clearcoat=0.9_dp))
        call project%set_texture("Turquoise water",field="0.73+0.27*noise(70*u+2*sin(25*v),42*v)",pixels=256)
        call check(project%err)
        call beam([-9500,-8200,-1420]*1.0_rk,[13300,200,1420]*1.0_rk,"Pool lip",floor_finish)
        call beam([-9500,-4800,-1420]*1.0_rk,[13300,200,1420]*1.0_rk,"Coping",floor_finish)
        do i = 1, 2
            call beam(real([-9500+13100*(i-1),-8000,-1420],rk),[200,3200,1420]*1.0_rk,numbered("Pool edge",i),floor_finish)
        end do
        do i = 1, 3
            call beam(real([4300,-4600-i*790,-380],rk),[4440.0_rk,790.0_rk,380.0_rk-i*95],numbered("Entry step",i),floor_finish)
        end do

        ! Narrow cypresses leave the long pool facade unobstructed.
        do i = 1, size(centers,2)
            x = centers(1,i)
            y = centers(2,i)
            height = 3850+540*mod(2*i,5)
            call tree%ring([x,y,-380.0_rk],118.0_rk,8.0_rk,780.0_rk)
            if (i==1) then
                call part(tree,"Cypress trunk 1",wood,material(rgb=[180,98,51],roughness=0.63_dp),item)
                call project%set_texture(wood,field="0.79+0.21*noise(40*u+1.6*sin(8*v),5*v)",pixels=256)
                call check(project%err)
            else
                call part(tree,numbered("Cypress trunk",i),wood,item=item)
            end if
            call planting%add(item)
            meridian(:6,1) = [240,610,690,540,290,18]
            meridian(7:,1) = 8
            meridian(:,2) = 0
            meridian(:6,3) = 240+height*[0.0_rk,0.015_rk,0.28_rk,0.69_rk,0.89_rk,1.0_rk]
            meridian(7:,3) = meridian(:6,3)
            call profile%define(counts=[6,2],points=meridian)
            call tree%revolve(profile,pivot=0*z_axis,axis=z_axis,angle=2*pi)
            call tree%transform(offset=[x,y,0.0_rk])
            if (i==1) then
                call part(tree,"Cypress 1","Evergreen",material(rgb=[37,97,76],roughness=0.9_dp),item)
            else
                call part(tree,numbered("Cypress",i),"Evergreen",item=item)
            end if
            call planting%add(item)
        end do
        call group(planting,"Garden planting")
    end subroutine garden

    subroutine envelope()
        type(target) :: item
        type(selection_t) :: roof, pergola
        type(connection_t) :: joints(2)
        integer :: i
        real(rk) :: offset(3)

        ! One continuous roof, with node sharing across the three structural bays.
        do i = 1, 3
            offset = [-9450+(i-1)*5250,-2800,6650]
            if (i==1) then
                call beam(offset,[5250,9450,450]*1.0_rk,"West roof",white,material(rgb=[249,246,233]),item)
            else
                call beam(offset,[5250,9450,450]*1.0_rk,numbered("Roof bay",i),white,item=item)
                call joints(i-1)%define(i-1,2,i,1)
            end if
            call roof%add(item)
        end do
        call group(roof,"Roof slab",joints,[18,32,2])
        call beam([-9450,-2800,7100]*1.0_rk,[15750,9450,105]*1.0_rk,"Roof membrane",steel, &
            material(rgb=[48,59,68],metallic=0.51_dp))
        call beam([-9220,-2700,3200]*1.0_rk,[18720,6460,450]*1.0_rk,"Cantilever",white)
        ! The opening between the rear floor slabs is the stairwell.
        call beam([-9220,3760,3200]*1.0_rk,[4720,2890,450]*1.0_rk,"Landing",white)
        call beam([500,3760,3200]*1.0_rk,[9000,2890,450]*1.0_rk,"Upper hall",white)
        call beam([-8500,6100,0]*1.0_rk,[17000,200,3200]*1.0_rk,"Rear wall",white)
        call beam([-8500,6100,3650]*1.0_rk,[14100,200,3000]*1.0_rk,"Rear gallery",white)
        call beam([-8500,-1680,0]*1.0_rk,[240,7780,3200]*1.0_rk,"West wall",white)
        call beam([-8500,-2700,3650]*1.0_rk,[310,8800,3000]*1.0_rk,"Upper return",white)
        call beam([5300,-1220,3650]*1.0_rk,[300,7320,3000]*1.0_rk,"East wall",white)
        ! A continuous opaque pier splits the glazing on both floors.
        call beam([-2630,-2700,3650]*1.0_rk,[1380,1610,3000]*1.0_rk,"Upper core",stone)
        call beam([-2630,-2700,0]*1.0_rk,[1380,1610,3200]*1.0_rk,"Lower core",stone)
        call beam([-2630,-2700,7205]*1.0_rk,[1380,1610,570]*1.0_rk,"Roof vent",stone)
        do i = 1, 4
            call beam(real([-2630+1260*mod(i-1,2),-2700+1490*((i-1)/2),7775],rk),[120,120,280]*1.0_rk, &
                numbered("Hood support",i),steel)
        end do
        call beam([-2710,-2780,8055]*1.0_rk,[1540,1770,120]*1.0_rk,"Weather hood",steel)
        ! Door has 10 mm reveals, 12 mm sill clearance and an unobstructed inward sweep.
        call beam([8316,-1960,0]*1.0_rk,[68,440,3200]*1.0_rk,"Corner column",steel)
        call beam([5770,-1960,0]*1.0_rk,[220,440,3200]*1.0_rk,"Hinge jamb",wood)
        call beam([7330,-1960,0]*1.0_rk,[986,440,3200]*1.0_rk,"Latch wall",wood)
        call beam([5990,-1960,2810]*1.0_rk,[1340,440,390]*1.0_rk,"Entrance head",wood)
        call beam([6140,-1890,0]*1.0_rk,[40,40,12]*1.0_rk,"Floor pivot",steel)
        call beam([6140,-1890,2800]*1.0_rk,[40,40,10]*1.0_rk,"Door swivel",steel)
        call wall("Pool facade",[-8226,-1570,0],[5562,0,3200],4)
        call wall("Dining room",[-1216,-1570,0],[6952,0,3200],4)
        call wall("East glazing",[8350,-1486,0],[0,7552,3200],5)
        call wall("West bedroom",[-8156,-1160,3650],[5492,0,3000],4)
        call wall("East bedroom",[-1216,-1160,3650],[6482,0,3000],4,slider=.true.)
        call wall("Balcony",[-1216,-2570,3650],[10576,0,1080],6)
        call wall("Side balustrade",[9360,-2570,3650],[0,8800,1080],5,shared_corner=.true.)
        call wall("Rear balustrade",[5634,6230,3650],[3726,0,1080],2,shared_end=.true.)
        call wall("Stair guard",[-4500,3726,3650],[5000,0,1080],4)
        ! The terrace edge girder carries the timber beyond the roof soffit.
        call beam([6100,-2260,6450]*1.0_rk,[200,8105,200]*1.0_rk,"Ledger",steel,item=item)
        call pergola%add(item)
        do i = 1, 2
            call beam(real([9050,-2260+7940*(i-1),3650],rk),[165,165,2800]*1.0_rk, &
                numbered("Pergola post",i),steel,item=item)
            call pergola%add(item)
        end do
        call beam([9050,-2260,6450]*1.0_rk,[165,8105,175]*1.0_rk,"Pergola beam",steel,item=item)
        call pergola%add(item)
        do i = 1, 15
            call beam(real([6300,-2240+568*(i-1),6625],rk),[3170,110,220]*1.0_rk,numbered("Pergola rafter",i),wood,item=item)
            call pergola%add(item)
        end do
        call group(pergola,"Sun terrace")
    end subroutine envelope

    subroutine wall(label, start, extent, panes, shared_corner, shared_end, slider)
        character(*), intent(in) :: label
        integer, intent(in) :: start(3), extent(3), panes
        logical, optional, intent(in) :: shared_corner, shared_end, slider
        type(surface_t) :: pane
        type(selection_t) :: glazing, framing
        type(target) :: item
        real(rk) :: base(3), run(3), p(4,3), height, gap(3)
        integer :: i

        height = extent(3)
        run = real([extent(1),extent(2),0],rk)/panes
        gap = 34 * run / norm2(run)
        do i = 0, panes
            base = start+i*run
            if (.not.((i==0.and.present(shared_corner)).or.(i==panes.and.present(shared_end)))) then
                call beam(base-[34,34,0],[68.0_rk,68.0_rk,height],numbered(label//" post",i+1),steel,item=item)
                call framing%add(item)
            end if
            if (i==panes) exit
            if (present(slider) .and. i==panes-1) cycle
            ! Glazing sits between the head, sill and mullions. Adjacent walls share the corner post.
            call beam(base+2*gap-[34,34,0],run-4*gap+[68,68,64], &
                numbered(label//" sill",i+1),steel,item=item)
            call framing%add(item)
            call beam(base+2*gap-[34,34,0]+(height-52)*z_axis,run-4*gap+[68,68,52], &
                numbered(label//" head",i+1),steel,item=item)
            call framing%add(item)
            p(1,:) = base+gap+64*z_axis
            p(2,:) = base+run-gap+64*z_axis
            p(3,:) = base+gap+(height-52)*z_axis
            p(4,:) = base+run-gap+(height-52)*z_axis
            call pane%define(counts=[2,2],points=p)
            if (i==0 .and. label=="Pool facade") then
                call skin(pane,label//" 1",glass,material(rgb=[69,142,163],opacity=0.37_dp,clearcoat=0.65_dp),item)
            else
                call skin(pane,numbered(label,i+1),glass,item=item)
            end if
            call glazing%add(item)
        end do
        call group(framing,label//" frame")
        call group(glazing,label)
    end subroutine wall

    subroutine terrace()
        type(selection_t) :: trim, seats
        type(volume_t) :: member
        type(target) :: item
        real(rk) :: corners(8,3), x
        integer :: i, j

        ! Keep deck posts off the pool edge. A pair of recliners has a
        ! sloping back and a clear, continuous path to the entrance steps.
        do i = 1, 2
            x = -7970+2430*(i-1)
            do j = 1, 2
                call beam([x+1750*(j-1),-4030.0_rk,0.0_rk],[105,775,276]*1.0_rk, &
                    numbered("Recliner foot",2*i+j-2),steel,item=item)
                call seats%add(item)
            end do
            call beam([x-140,-4130.0_rk,276.0_rk],[2070,975,94]*1.0_rk,numbered("Sun bed",i),wood,item=item)
            call seats%add(item)
            call beam([x+460,-4110.0_rk,370.0_rk],[1430,935,114]*1.0_rk,numbered("Cushion",i),white,item=item)
            call seats%add(item)
            corners(:,1) = x+[-136,460,-136,460,-136,460,-136,460]
            corners(:,2) = [-4110,-4110,-3175,-3175,-4110,-4110,-3175,-3175]
            corners(:,3) = [790,370,790,370,904,484,904,484]
            call member%define(counts=[2,2,2],points=corners)
            call part(member,numbered("Inclined rest",i),white,item=item)
            call seats%add(item)
        end do
        call group(seats,"Pool deck seating")
        do i = 1, 12
            call beam(real([7338+80*(i-1),-2015,0],rk),[48,55,3200]*1.0_rk,numbered("Entry batten",i),wood,item=item)
            call trim%add(item)
        end do
        call beam([-9220,-2745,3260]*1.0_rk,[18720,45,65]*1.0_rk,"Slab drip edge",steel,item=item)
        call trim%add(item)
        call beam([-9450,-2845,6770]*1.0_rk,[15750,45,65]*1.0_rk,"Eaves",steel,item=item)
        call trim%add(item)
        call beam([9500,-2745,3260]*1.0_rk,[45,9395,65]*1.0_rk,"Balcony trim",steel,item=item)
        call trim%add(item)
        call group(trim,"Facade details")
    end subroutine terrace

    subroutine interiors()
        type(selection_t) :: stairs, furniture
        type(target) :: item
        type(light_t) :: fixture
        type(volume_t) :: member
        integer :: i
        real(rk) :: step(3), start(3), nodes(8,3), edge
        real(rk), parameter :: centers(3,4) = reshape([ -5800,1200,3160, 2650,1200,3160, &
            -5300,1500,6610, 2110,1800,6610 ],[3,4])

        ! Folded steel pans support each oak tread. Both rails follow the stair pitch.
        step = [250.0_rk,0.0_rk,182.5_rk]
        do i = 1, 20
            start = [-4750,4520,-48]+i*step
            call beam(start,[250,1390,48]*1.0_rk,numbered("Tread",i),wood,item=item)
            call stairs%add(item)
            call beam(start-12*z_axis,[250,1390,12]*1.0_rk,numbered("Pan",i),steel,item=item)
            call stairs%add(item)
            call beam(start-182.5_rk*z_axis,[12.0_rk,1390.0_rk,170.5_rk],numbered("Riser",i),steel,item=item)
            call stairs%add(item)
        end do
        do i = 1, 2
            edge = 4480+1430*(i-1)
            nodes(:,1) = [-4500,500,-4500,500,-4500,500,-4500,500]
            nodes(:,2) = edge+[0,0,40,40,0,0,40,40]
            nodes(:,3) = [0,3650,0,3650,192,3842,192,3842]
            call member%define(counts=[2,2,2],points=nodes)
            call part(member,numbered("Side stringer",i),steel,item=item)
            call stairs%add(item)
            nodes(:,3) = nodes(:,3)+[1060,1060,1060,1060,918,918,918,918]
            call member%define(counts=[2,2,2],points=nodes)
            call part(member,numbered("Handrail",i),wood,item=item)
            call stairs%add(item)
            nodes(:,3) = nodes(:,3)-[868,868,868,868,50,50,50,50]
            nodes(1:4,2) = nodes(1:4,2)+[14,14,-14,-14]
            nodes(5:8,2) = nodes(1:4,2)
            call member%define(counts=[2,2,2],points=nodes)
            call part(member,numbered("Stair screen",i),glass)
        end do
        call group(stairs,"Gallery stair")
        call beam([-7640,260,0]*1.0_rk,[3700,1020,480]*1.0_rk,"Sofa", "Linen", &
            material(rgb=[233,205,158],roughness=0.87_dp),item)
        call furniture%add(item)
        call beam([-7640,1280,0]*1.0_rk,[3700,245,960]*1.0_rk,"Backrest","Linen",item=item)
        call furniture%add(item)
        call beam([-6720,-890,0]*1.0_rk,[1940,690,340]*1.0_rk,"Coffee table",wood,item=item)
        call furniture%add(item)
        call beam([710,730,0]*1.0_rk,[3800,1120,900]*1.0_rk,"Kitchen island",wood,item=item)
        call furniture%add(item)
        call beam([630,650,900]*1.0_rk,[3960,1280,85]*1.0_rk,"Worktop",white,item=item)
        call furniture%add(item)
        do i = 1, 3
            call beam(real([1400+(i-1)*1100,120,0],rk),[175,175,600]*1.0_rk,numbered("Stool leg",i),steel,item=item)
            call furniture%add(item)
            call beam(real([1240+(i-1)*1100,-40,600],rk),[495,495,120]*1.0_rk,numbered("Seat",i),wood,item=item)
            call furniture%add(item)
        end do
        call beam([-2540,-1090,3650]*1.0_rk,[240,3680,3000]*1.0_rk,"Bedroom divider",white)
        call beam([-2540,2590,5920]*1.0_rk,[240,1102,730]*1.0_rk,"Passage head",white)
        do i = 1, 2
            start = [-6800+(i-1)*6950,530,3650]
            call beam(start,[2300,2640,480]*1.0_rk,numbered("Bed frame",i),wood,item=item)
            call furniture%add(item)
            call beam(start+[-20,-20,480],[2340,2680,310]*1.0_rk,numbered("Bedding",i),"Linen",item=item)
            call furniture%add(item)
            call beam(start+[0,2640,0],[2300,180,1460]*1.0_rk,numbered("Headboard",i),wood,item=item)
            call furniture%add(item)
        end do
        call group(furniture,"Interior furnishings")
        ! The four recessed luminaires are editable project lights, not baked textures.
        do i = 1, size(centers,2)
            call beam(centers(:,i)-[780,260,0], [1560,520,40]*1.0_rk,numbered("Ceiling panel",i),"Linen")
            fixture = light_t(kind=light_rectangle, position=centers(:,i)-[0,0,10], direction=[0,0,-1], &
                width=1560.0_dp,height=520.0_dp,color=[1.0_dp,0.66_dp,0.35_dp],intensity=12.0_dp, &
                shadows=.true.,samples=4)
            call project%set_light(numbered("Recessed light",i),fixture)
            call check(project%err)
        end do
    end subroutine interiors

    subroutine screens()
        type(model) :: design
        type(frame_t) :: hinge
        type(volume_t) :: blade
        type(selection_t) :: fins, leaves, door, bearings
        type(target) :: item
        integer, parameter :: count = 19
        character(32) :: names(count+7)
        integer, parameter :: profile(6,5) = reshape([ &
             3610,-1260,3665,49,46,2970, 5217,-1260,3665,49,46,2970, &
             3659,-1260,3665,1558,46,54, 3659,-1260,6581,1558,46,54, &
             3659,-1245,3719,1558,16,2862],[6,5])
        integer :: i

        ! The pivot passes through each fin so it opens without moving its supports.
        call design%set_parameter("ScreenAngle","32 deg")
        call design%set_parameter("DoorAngle","22 deg")
        call design%set_parameter("TerraceOpening","900 mm")
        ! The bounding circle of a fin clears both the neighbouring fin and the jamb.
        if (hypot(58.0_rk,270.0_rk)>=290) error stop "Overlapping shutter paths"
        do i = 1, count
            hinge%origin = [-8070+290*(i-1),-2120,3680]
            call blade%box([58,270,2940]*1.0_rk,[2,2,2],frame=hinge)
            names(i) = numbered("Sun screen",i)
            call design%add_snapshot(numbered("Fin blank",i),blade)
            call design%rotate(names(i),numbered("Fin blank",i),z_axis,"ScreenAngle",pivot=hinge%origin+[29,135,0])
            call blade%ring(hinge%origin+[29,135,-30],24.0_rk,7.0_rk,30.0_rk)
            call part(blade,numbered("Sill pivot",i),steel,item=item)
            call bearings%add(item)
            call blade%ring(hinge%origin+[29,135,2940],24.0_rk,7.0_rk,30.0_rk)
            call part(blade,numbered("Head pivot",i),steel,item=item)
            call bearings%add(item)
        end do
        call group(bearings,"Shutter bearings")
        hinge%origin = [6000,-1915,12]
        call blade%box([1320,90,2788]*1.0_rk,[2,2,2],frame=hinge)
        call design%add_snapshot("Door blank",blade)
        names(count+1) = "Pivot door"
        call design%rotate(names(count+1),"Door blank",z_axis,"DoorAngle",pivot=[6160,-1870,12])
        hinge%origin = [7130,-2010,710]
        call blade%box([56,95,1330]*1.0_rk,[2,2,2],frame=hinge)
        call design%add_snapshot("Pull blank",blade)
        names(count+2) = "Door pull"
        call design%rotate(names(count+2),"Pull blank",z_axis,"DoorAngle",pivot=[6160,-1870,12])
        ! The outside track clears the fixed mullions by 20 mm. Translate the
        ! glass and all four stiles together, including at the fully open stop.
        do i = 1, 2
            call beam(real([1980,-1270,3650+2985*(i-1)],rk),[3310,66,15]*1.0_rk,numbered("Sliding track",i),steel)
        end do
        do i = 1, size(profile,2)
            hinge%origin = profile(1:3,i)
            call blade%box(real(profile(4:6,i),rk),[2,2,2],frame=hinge)
            call design%add_snapshot(numbered("Stock section",i),blade)
            names(count+2+i) = numbered("Sliding panel",i)
            call design%move(names(count+2+i),numbered("Stock section",i), &
                [character(16) :: "-TerraceOpening","0 mm","0 mm"])
        end do
        if (.not. design%err%ok) error stop design%message()
        call project%add(design,names,leaves)
        call check(project%err)
        do i = 1, count
            call fins%add(leaves%at(i))
        end do
        call project%assign_material(leaves%at(count+1),steel)
        call check(project%err)
        call project%assign_material(leaves%at(count+2),floor_finish)
        call check(project%err)
        call door%add(leaves%at(count+1))
        call door%add(leaves%at(count+2))
        call group(door,"Entrance leaf")
        call door%clear()
        do i = count+3, count+6
            call door%add(leaves%at(i))
        end do
        call project%assign_material(door,steel)
        call check(project%err)
        call project%assign_material(leaves%at(count+7),glass)
        call check(project%err)
        call door%add(leaves%at(count+7))
        call group(door,"Terrace slider")
        call project%assign_material(fins,wood)
        call check(project%err)
        call group(fins,"Bedroom shutters")
    end subroutine screens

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

end program example_villa
