!> Orbital laboratory. X follows the transverse truss, Y the docking axis.
program example_station
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use forcad_core, only: diagnostic, rk, frame_t => frame, model, surface_t => surface, volume_t => volume, &
        connection_t => connection
    use forcad_render, only: material, light_t => light
    use forcad_studio, only: application, document_t => document, target, selection_t => selection
    implicit none(type, external)

    ! All lengths are in millimetres.
    real(rk), parameter :: pi = acos(-1.0_rk), z_axis(3) = [0, 0, 1]
    real(rk), parameter :: zero(3) = 0, transverse(3) = [1,0,0], docking(3) = [0,1,0]
    real(rk), parameter :: drives(4) = [-33300,-18100,18100,33300]

    character(*), parameter :: output = "build/station.fcad"
    real(dp), parameter :: camera_eye(3) = [0.65_dp, -1.0_dp, 0.58_dp], vertical(3) = [0, 0, 1]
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

    call build_station()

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

    subroutine build_station()
        call laboratory()
        call junction()
        call observatory()
        call truss()
        call radiators()
        call arrays()
    end subroutine build_station

    function barrel(start, axis, radius, bore, length) result(body)
        real(rk), intent(in) :: start(3), axis(3), radius, bore, length
        type(volume_t) :: body
        type(frame_t) :: placement
        logical :: ok

        call placement%from_normal(start, axis, ok)
        if (.not. ok) error stop "Invalid station module axis"
        call body%ring(zero, radius, bore, length, frame=placement)
    end function barrel

    subroutine laboratory()
        type(volume_t) :: body
        type(target) :: item
        type(selection_t) :: lab, modules
        type(connection_t) :: joints(2)
        real(rk) :: y, section(4,3)
        type(surface_t) :: skin
        integer :: i, j

        ! Adjacent pressure shells share circular end faces. Hatches and thermal
        ! blankets are independent hardware and do not enter the wall mesh.
        do i = 1, 3
            y = -18750 + 5250*(i-1)
            body = barrel([0.0_rk,y,0.0_rk], docking, 2700.0_rk, 2450.0_rk, 5250.0_rk)
            if (i==1) then
                call part(body, "Forward lab", "Ceramic", material(rgb=[233,239,247], roughness=0.61_dp), item)
            else
                call part(body, numbered("Research bay",i-1), "Ceramic", item=item)
                call joints(i-1)%define(i-1,6,i,5)
            end if
            call lab%add(item)
        end do
        call group(lab, "Pressure shell", joints, [48,2,12])
        call part(barrel([0,-19200,0]*1.0_rk, docking, 2810.0_rk, 850.0_rk, 450.0_rk), "End bulkhead", &
            "Alloy", material(rgb=[143,165,184], metallic=0.78_dp))
        call part(barrel([0,-20400,0]*1.0_rk, docking, 1740.0_rk, 840.0_rk, 1200.0_rk), "Docking adapter", &
            "Thermal foil", material(rgb=[238,150,44], metallic=0.55_dp, roughness=0.41_dp))
        call part(barrel([0,-20800,0]*1.0_rk, docking, 1480.0_rk, 25.0_rk, 400.0_rk), "Closed hatch", &
            "Graphite", material(rgb=[37,53,71], metallic=0.4_dp))
        call part(barrel([0,-21020,0]*1.0_rk, docking, 1530.0_rk, 1100.0_rk, 220.0_rk), "Coupling lip", "Ceramic")
        do i = 1, 3
            y = -18750 + i*5250
            call part(barrel([0.0_rk,y-500,0.0_rk], docking, 2880.0_rk, 2700.0_rk, 500.0_rk), &
                numbered("Lab coupling",i), "Alloy", item=item)
            call modules%add(item)
            ! Three separate thermal blankets wrap the pressure wall in each bay.
            section(:,1) = [2700,2770,2700,2770]
            section(:,2) = y+[-4890,-4890,-870,-870]
            section(:,3) = 0
            call skin%define(counts=[2,2],points=section)
            do j = 1, 3
                call body%revolve(skin,pivot=zero,axis=docking,angle=0.59_rk*pi)
                call body%transform(angles=[0.0_rk,2*pi*(j-1)/3,0.0_rk])
                call part(body,numbered("Thermal blanket",3*(i-1)+j),"Ceramic",item=item)
                call modules%add(item)
            end do
        end do
        call group(modules, "Laboratory fittings")
        call part(barrel([0,3000,0]*1.0_rk,docking,2420.0_rk,2200.0_rk,11200.0_rk), "Habitat", "Ceramic")
        call part(barrel([0,14200,0]*1.0_rk,docking,2420.0_rk,900.0_rk,350.0_rk),"Docking bulkhead","Alloy")
        call part(barrel([0,14550,0]*1.0_rk,docking,1960.0_rk,1750.0_rk,3600.0_rk), "Transfer vehicle", "Thermal foil")
        call part(barrel([0,18150,0]*1.0_rk,docking,1960.0_rk,160.0_rk,250.0_rk), "Aft bulkhead", "Alloy")
        call part(barrel([0,18400,0]*1.0_rk,docking,920.0_rk,160.0_rk,480.0_rk), "Aft coupling", "Graphite")
        do i = 1, 4
            call part(barrel(real([0,3200+(i-1)*3500,0],rk), docking, 2540.0_rk, 2420.0_rk, 420.0_rk), &
                numbered("Habitat band",i), "Alloy")
        end do
    end subroutine laboratory

    ! Four rational sectors make a square bulkhead with a circular passage.
    ! Taller side walls span the full node and the end plates fit between them.
    subroutine junction()
        type(volume_t) :: block
        type(selection_t) :: node
        type(target) :: item
        real(rk), parameter :: c = sqrt(0.5_rk), arc(3) = [c,2*c,c], weight(3) = [1.0_rk,c,1.0_rk]
        real(rk), parameter :: radii(4) = [2450,2200,2240,2240]
        real(rk) :: points(12,3), weights(12), radial(3), tangent(3), axis(3), offset(3), u(3), v(3)
        integer :: face, i, j, k, n

        do face = 1, 4
            if (face<=2) then
                axis = (2*face-3)*docking
                u = transverse
                v = (3-2*face)*z_axis
            else
                axis = (2*face-7)*transverse
                u = docking
                v = (2*face-7)*z_axis
            end if
            do i = 0, 3
                radial = anint(cos(i*pi/2))*u+anint(sin(i*pi/2))*v
                tangent = anint(cos(i*pi/2))*v-anint(sin(i*pi/2))*u
                n = 0
                do k = 0, 1
                    offset = (2780+220*k)*axis
                    do j = 1, 3
                        points(n+1,:) = offset+radii(face)*(arc(j)*radial+c*(j-2)*tangent)
                        points(n+2,:) = offset+[3000,2780,2780]*(radial+(j-2)*tangent)
                        weights(n+1:n+2) = weight(j)
                        n = n+2
                    end do
                end do
                call block%define(counts=[2,3,2],points=points,weights=weights)
                call part(block,numbered("Node sector",4*(face-1)+i+1),"Thermal foil",item=item)
                call node%add(item)
            end do
        end do
        do i = 1, 2
            call beam(real([-3000,-3000,-3000+5780*(i-1)],rk),[6000,6000,220]*1.0_rk, &
                numbered("Node cover",i),"Alloy",item=item)
            call node%add(item)
        end do
        call group(node,"Four-port service node")
    end subroutine junction

    subroutine observatory()
        type(volume_t) :: reflector
        type(surface_t) :: meridian
        type(frame_t) :: antenna
        real(rk), parameter :: focus = 2400, hub = 185, rim = 3500
        real(rk) :: p(6,3), axis(3), vertex(3), tip(3), port(3), theta, r(3)
        logical :: ok
        integer :: i

        call part(barrel([0,0,3000]*1.0_rk,z_axis,1820.0_rk,1550.0_rk,2400.0_rk), "Antenna turret", "Ceramic")
        call part(barrel([0,0,5400]*1.0_rk,z_axis,1820.0_rk,120.0_rk,260.0_rk), "Bearing plate", "Alloy")
        call part(barrel([0,0,5660]*1.0_rk,z_axis,640.0_rk,100.0_rk,660.0_rk), "Gimbal", "Graphite")
        vertex = [0,0,6720]
        axis = [0.2_rk,-0.56_rk,0.8_rk]
        axis = axis/norm2(axis)
        call antenna%from_normal(vertex,axis,ok)
        if (.not.ok) error stop "Invalid antenna mounting angle"
        ! Exact quadratic z = r**2/(4*f). Use the same frame for the feed and tripod.
        r = [hub,0.5_rk*(hub+rim),rim]
        p(:3,1) = r
        p(:3,2) = 0
        p(:3,3) = [hub**2,hub*rim,rim**2]/(4*focus)
        p(4:,:) = p(:3,:)
        p(4:,3) = p(:3,3)-90
        do i = 1, 6
            p(i,:) = antenna%point_to_world(p(i,:))
        end do
        call meridian%define(points=p, counts=[3,2])
        call reflector%revolve(meridian,pivot=vertex,axis=axis,angle=2*pi)
        call part(reflector,"Parabolic reflector","Ceramic")
        call part(barrel(vertex-680*axis,axis,hub,65.0_rk,700.0_rk),"Reflector hub","Graphite")
        tip = vertex+focus*axis
        call part(barrel(tip,axis,335.0_rk,105.0_rk,460.0_rk),"Focal feed","Thermal foil")
        do i = 1, 3
            theta = 2*pi*i/3
            port = antenna%point_to_world([rim*cos(theta),rim*sin(theta),rim**2/(4*focus)])
            call part(barrel(port,tip-port,55.0_rk,28.0_rk,norm2(tip-port)),numbered("Feed leg",i),"Alloy")
        end do
    end subroutine observatory

    subroutine truss()
        type(selection_t) :: structure
        type(target) :: item
        type(volume_t) :: strut
        real(rk) :: pos(3), delta(3), axis(3), x, pitch
        real(rk), parameter :: start(3) = [10350.0_rk,drives(3:4)+1250], stop(3) = [drives(3:4)-1250,39750.0_rk]
        integer, parameter :: panels(3) = [3,6,3]
        integer :: side, i, j, k, n

        do side = -1, 1, 2
            axis = side*transverse
            call part(barrel(3000*axis,axis,2460.0_rk,2240.0_rk,7070.0_rk), "Airlock", "Ceramic", item=item)
            call structure%add(item)
            call part(barrel(10070*axis,axis,2460.0_rk,100.0_rk,280.0_rk),"End frame","Alloy",item=item)
            call structure%add(item)
            do j = 1, 3
                call part(barrel((3100+3000*(j-1))*axis,axis,2580.0_rk,2460.0_rk,460.0_rk), &
                    numbered("Airlock band",j), "Alloy", item=item)
                call structure%add(item)
            end do
            ! Terminate each bay at its journal face, including the shear bracing.
            n = 0
            do k = 1, size(start)
                pitch = (stop(k)-start(k))/panels(k)
                do j = -1, 1, 2
                    do i = -1, 1, 2
                        pos = start(k)*axis+[0,i*820,j*940]
                        call part(barrel(pos,axis,145.0_rk,80.0_rk,stop(k)-start(k)), &
                            numbered("Longeron",4*(k-1)+2+j+(i+1)/2),"Alloy",item=item)
                        call structure%add(item)
                    end do
                    do i = 1, panels(k)
                        x = start(k)+(i-1)*pitch
                        pos = x*axis+[0,j*820,940*(-1)**i]
                        delta = pitch*axis-[0,0,1880*(-1)**i]
                        strut = barrel(pos+0.05_rk*delta,delta,92.0_rk,48.0_rk,0.9_rk*norm2(delta))
                        n = n+1
                        call part(strut,numbered("Vertical brace",n),"Ceramic",item=item)
                        call structure%add(item)
                        pos = x*axis+[0,820*(-1)**i,j*940]
                        delta = pitch*axis-[0,1640*(-1)**i,0]
                        strut = barrel(pos+0.05_rk*delta,delta,92.0_rk,48.0_rk,0.9_rk*norm2(delta))
                        call part(strut,numbered("Plan brace",n),"Alloy",item=item)
                        call structure%add(item)
                    end do
                end do
            end do
            call part(barrel(39750*axis,axis,1540.0_rk,25.0_rk,440.0_rk), "Outboard cap", "Alloy", item=item)
            call structure%add(item)
            call group(structure, merge("Starboard boom","Port side boom",side==1))
            call structure%clear()
        end do
        do i = 1, size(drives)
            ! All four chord ends must seat entirely on the annular journal face.
            if (abs(hypot(820.0_rk,940.0_rk)-1085)+145>485) error stop "Truss fouls the journal"
            call part(barrel((drives(i)-1250)*transverse,transverse,1570.0_rk,600.0_rk,2500.0_rk), &
                numbered("Journal",i),"Alloy")
            call part(barrel((drives(i)-1100)*transverse,transverse,1900.0_rk,1572.0_rk,2200.0_rk), &
                numbered("Tracking drive",i), "Thermal foil")
        end do
    end subroutine truss

    subroutine radiators()
        ! Each heat exchanger bolts to the two collars of its own airlock.
        type(selection_t) :: bank
        type(target) :: item
        integer :: side, i, j, x

        do side = -1, 1, 2
            x = merge(3570,-9090,side==1)
            do j = 0,1
                call part(barrel(real([x+4840*j,0,0],rk),transverse,2650.0_rk,2460.0_rk,680.0_rk), &
                    numbered("Thermal collar",j+1),"Graphite",item=item)
                call bank%add(item)
                call beam(real([x+220+4840*j,2650,-130],rk),[240,10500,260]*1.0_rk, &
                    numbered("Coolant manifold",j+1),"Alloy",item=item)
                call bank%add(item)
            end do
            do i = 1, 7
                call beam(real([x+460,2700+(i-1)*1490,-65],rk),[4600,1410,130]*1.0_rk, &
                    numbered("Radiator leaf",i),"Ceramic",item=item)
                call bank%add(item)
                call beam(real([x+460,4110+(i-1)*1490,-100],rk),[4600,80,200]*1.0_rk, &
                    numbered("Heat pipe",i),"Alloy",item=item)
                call bank%add(item)
            end do
            call group(bank,merge("Starboard radiator","Port side radiator",side==1))
            call bank%clear()
        end do
    end subroutine radiators

    ! A rational circular seat bears on the rotor. The outer face is flat
    ! across the root of the blanket spar.
    subroutine drive_saddle(body,root)
        type(volume_t), intent(out) :: body
        real(rk), intent(in) :: root
        real(rk), parameter :: radius=1900, rise=230, c=sqrt(1-(rise/radius)**2)
        real(rk) :: p(12,3), w(12)
        integer :: i, k

        do i = 1, 2
            k = 6*(i-1)
            p(k+1:k+6,1) = (2*i-3)*1010
            p(k+1:k+6,2) = [radius*c,root,radius/c,root,radius*c,root]
            p(k+1:k+6,3) = [-rise,-rise,0.0_rk,0.0_rk,rise,rise]
            w(k+1:k+6) = [1.0_rk,1.0_rk,c,c,1.0_rk,1.0_rk]
        end do
        call body%define(counts=[2,3,2],points=p,weights=w)
        if (.not.body%err%ok) error stop body%err%get_message()
    end subroutine drive_saddle

    ! Build a single panel in its own frame. All eight blankets rotate about
    ! the common shaft, including their rails and front collector strips.
    subroutine arrays()
        integer, parameter :: rows = 7, parts = 4+2*(rows+1)+2*rows, wings = 2*size(drives)
        type(model) :: design
        type(frame_t) :: mount
        type(volume_t) :: panel
        type(selection_t) :: outputs, bank, finishes(3)
        character(32) :: names(parts*wings), base
        integer :: i, j, side, n, k
        real(rk) :: lengths(3)
        integer, parameter :: half_width = 6250, spine = 240, root = 2350, pitch = 2980, rail = 140
        character(16) :: label

        call design%set_parameter("ArrayTilt","22 deg")
        ! Two independent strings of seven cassettes seat in each ladder frame.
        ! Radial clearance from the boom and the X footprint are invariant with tilt.
        if (minval(drives(2:)-drives(:3))<=2*(half_width+190)) error stop "Solar arrays overlap"
        if (drives(3)-(half_width+190)<=10350) error stop "Inboard wing hits the airlock"
        do j = 1, parts
            select case(j)
            case(1)
                mount%origin = [-spine,root,-230]
                lengths = [2*spine,rows*pitch+rail,460]
            case(2:3)
                mount%origin = [-6440+12690*(j-2),root,-160]
                lengths = [190,rows*pitch+rail,320]
            case(4)
                call drive_saddle(panel,real(root,rk))
            case(5:6+2*rows)
                mount%origin = [merge(-half_width,spine,mod(j,2)==1),root+pitch*((j-5)/2),-146]
                lengths = [half_width-spine,rail,292]
            case default
                k = j-7-2*rows
                mount%origin = [merge(-half_width,spine,mod(k,2)==0),root+rail+pitch*(k/2),-45]
                lengths = [half_width-spine,pitch-rail,90]
            end select
            if (j/=4) call panel%box(lengths,[2,2,2],frame=mount)
            base = numbered("Blanket blank",j)
            call design%add_snapshot(base,panel)
            call design%rotate(numbered("Tracking panel",j),base,transverse,"ArrayTilt")
            call design%rotate(numbered("Opposite panel",j),numbered("Tracking panel",j),transverse,pi)
        end do
        n = 0
        do i = 1, size(drives)
            do side = 1, 2
                do j = 1, parts
                    n = n+1
                    base = numbered(merge("Tracking panel","Opposite panel",side==1),j)
                    label = merge("Cell string","Wing rib   ",j>6+2*rows)
                    if (j<=4) label = "Wing spar"
                    names(n) = numbered(trim(label),2*i+side-2)//numbered(" part",j)
                    call design%move(names(n),base,drives(i)*transverse)
                end do
            end do
        end do
        if (.not. design%err%ok) error stop design%message()
        call project%add(design,names,outputs)
        call check(project%err)
        do i = 1, wings
            do j = 1, parts
                n = (i-1)*parts+j
                k = merge(1,merge(2,3,j<5),j>6+2*rows)
                call finishes(k)%add(outputs%at(n))
                call bank%add(outputs%at(n))
            end do
            call group(bank, numbered("Photovoltaic wing",i))
            call bank%clear()
        end do
        call project%set_material(finishes(1),material(rgb=[48,93,182],metallic=0.32_dp,clearcoat=0.6_dp),"Silicon")
        call check(project%err)
        call project%set_texture("Silicon",field="0.70+0.30*min(1,18*min(frac(12*u),frac(6*v)))",pixels=512)
        call check(project%err)
        call project%assign_material(finishes(2),"Thermal foil")
        call check(project%err)
        call project%assign_material(finishes(3),"Alloy")
        call check(project%err)
    end subroutine arrays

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

end program example_station
