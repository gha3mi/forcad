module studio_mesh_section
    use forcad_camera, only: viewport_camera,view_position,project_vertex
    use forcad_utils, only: mesh_hex_faces=>hex_face_perimeters
    use forcad, only: dp=>rk,coordinate_frame,world_frame,plane_xy,plane_yz,hex_plane_section,plane_edge_fraction
    implicit none(type, external)
    private
    public :: projected_front,mesh_section_face, build_mesh_section, mesh_boundary_cells, mesh_hex_faces

    integer, parameter :: max_polygon_nodes=12
    integer,parameter,public :: section_grid=4,section_fixed=5
    type,public :: mesh_section_settings
        integer :: mode=0
        logical :: exact=.false.,positive=.false.
        real(dp) :: distance=0.0_dp,fraction=0.5_dp
        type(coordinate_frame) :: fixed=world_frame
    contains
        procedure :: reference_frame
    end type

    type :: mesh_section_face
        real(dp) :: points(3,max_polygon_nodes)=0.0_dp
        integer :: count=0, cell=0, side=0
        logical :: front=.false.
    end type mesh_section_face

contains

    pure function reference_frame(self,working,grid) result(frame)
        class(mesh_section_settings),intent(in) :: self
        type(coordinate_frame),intent(in) :: working
        integer,intent(in) :: grid
        type(coordinate_frame) :: frame
        select case(self%mode)
        case(1)
            frame=working%on_plane(plane_yz)
        case(2)
            frame=working
            frame%axes=working%axes(:,[3,1,2])
        case(section_grid)
            frame=working%on_plane(grid)
        case(section_fixed)
            frame=self%fixed
        case default
            frame=working%on_plane(plane_xy)
        end select
    end function

    subroutine build_mesh_section(world,screen,cells,counts,lower,upper,frame,coordinate,positive,cap_front,faces,camera)
        type(viewport_camera),intent(in),optional :: camera
        real(dp), intent(in) :: world(:,:),screen(:,:),coordinate
        integer, intent(in) :: cells(:,:),counts(3),lower(3),upper(3)
        type(coordinate_frame),intent(in) :: frame
        logical, intent(in) :: positive,cap_front
        type(mesh_section_face), allocatable, intent(out) :: faces(:)
        type(mesh_section_face), allocatable :: buffer(:)
        type(mesh_section_face) :: face
        real(dp), allocatable :: heights(:)
        real(dp) :: tolerance,spacing
        integer :: strides(3),side,cell,nodes(8),corners(4),inside,i,j,k,base,step(2),extent(2),used

        logical :: perspective

        perspective=.false.
        if(present(camera))perspective=camera%distance>0
        allocate(heights(size(world,2)))
        do i=1,size(world,2)
            heights(i)=frame%plane_distance(world(:,i))-coordinate
        end do
        if(positive)heights=-heights
        spacing=max(maxval(abs(heights)),tiny(1.0_dp))
        tolerance=32.0_dp*epsilon(1.0_dp)*spacing
        if(all(heights<=tolerance))return
        allocate(buffer(0))
        used=0
        if(all(heights>=-tolerance))then
            call move_alloc(buffer,faces)
            return
        end if
        where(abs(heights)<=tolerance)heights=0.0_dp

        do side=1,6
            call mesh_boundary_cells(counts,lower,upper,side,base,step,extent)
            do j=0,extent(2)-1
                do i=0,extent(1)-1
                    cell=base+i*step(1)+j*step(2)
                    nodes=cells(cell,:)
                    if(all(heights(nodes)>=0.0_dp))cycle
                    corners=nodes(mesh_hex_faces(:,side))
                    inside=nodes(8)
                    if(mod(side,2)==0)inside=nodes(1)
                    if(perspective)then
                        call clip_mesh_face(world(:,corners),heights(corners),face)
                        call project_section(face,camera)
                    else
                        call clip_mesh_face(screen(:,corners),heights(corners),face)
                    end if
                    if(face%count<3)cycle
                    face%cell=cell
                    face%side=side
                    face%front=projected_front(screen(:,corners(1)),screen(:,corners(2)), &
                        screen(:,corners(4)),screen(:,inside),camera)
                    call append_face(buffer,used,face)
                end do
            end do
        end do

        strides=[1,counts(1)-1,product(counts(:2)-1)]
        do k=lower(3),upper(3)-1
            do j=lower(2),upper(2)-1
                do i=lower(1),upper(1)-1
                    cell=1+dot_product([i,j,k],strides)
                    nodes=cells(cell,:)
                    if(minval(heights(nodes))>=0.0_dp.or.maxval(heights(nodes))<0.0_dp)cycle
                    if(all(heights(nodes)<=0.0_dp))then
                        if(on_visible_boundary(nodes,counts,lower,upper,heights))cycle
                    end if
                    if(perspective)then
                        ! Section fractions belong to physical edges, before perspective division.
                        call cut_mesh_cell(world(:,nodes),world(:,nodes),heights(nodes),frame,face)
                        call project_section(face,camera)
                    else
                        call cut_mesh_cell(world(:,nodes),screen(:,nodes),heights(nodes),frame,face)
                    end if
                    if(face%count<3)cycle
                    face%cell=cell
                    face%front=cap_front
                    call append_face(buffer,used,face)
                end do
            end do
        end do
        if(used==size(buffer))then
            call move_alloc(buffer,faces)
        else
            faces=buffer(:used)
        end if
    end subroutine build_mesh_section

    pure subroutine clip_mesh_face(screen,heights,face)
        real(dp), intent(in) :: screen(3,4),heights(4)
        type(mesh_section_face), intent(out) :: face
        integer :: i,j
        real(dp) :: t

        face=mesh_section_face()
        do i=1,4
            j=mod(i,4)+1
            if(heights(i)<=0.0_dp)then
                face%count=face%count+1
                face%points(:,face%count)=screen(:,i)
            end if
            if((heights(i)<0.0_dp).eqv.(heights(j)<0.0_dp))cycle
            if(heights(i)==0.0_dp.or.heights(j)==0.0_dp)cycle
            face%count=face%count+1
            t=plane_edge_fraction(heights(i),heights(j))
            face%points(:,face%count)=(1.0_dp-t)*screen(:,i)+t*screen(:,j)
        end do
    end subroutine clip_mesh_face

    pure subroutine cut_mesh_cell(world,screen,heights,frame,face)
        real(dp),intent(in) :: world(3,8),screen(3,8),heights(8)
        type(coordinate_frame),intent(in) :: frame
        type(mesh_section_face),intent(out) :: face
        integer :: ends(2,12),i
        real(dp) :: t(12)
        call hex_plane_section(frame,world,heights,ends,t,face%count)
        do i=1,face%count
            face%points(:,i)=(1.0_dp-t(i))*screen(:,ends(1,i))+t(i)*screen(:,ends(2,i))
        end do
    end subroutine

    pure logical function on_visible_boundary(nodes,counts,lower,upper,heights) result(found)
        integer, intent(in) :: nodes(8),counts(3),lower(3),upper(3)
        real(dp), intent(in) :: heights(:)
        integer :: side,axis,plane,corner(3),stride(3),i

        found=.false.
        stride=[1,counts(1),product(counts(:2))]
        corner=[(mod((nodes(1)-1)/stride(i),counts(i)),i=1,3)]
        do side=1,6
            if(any(heights(nodes(mesh_hex_faces(:,side)))/=0.0_dp))cycle
            axis=(side+1)/2
            plane=merge(upper(axis)-1,lower(axis),mod(side,2)==0)
            if(corner(axis)/=plane)cycle
            found=.true.
            return
        end do
    end function on_visible_boundary

    pure subroutine project_section(face,camera)
        type(mesh_section_face),intent(inout) :: face
        type(viewport_camera),intent(in) :: camera
        integer :: i

        do i=1,face%count
            face%points(:,i)=project_vertex(camera,face%points(:,i))
        end do
    end subroutine

    pure logical function projected_front(origin,first,second,inside,camera) result(front)
        real(dp),intent(in) :: origin(3),first(3),second(3),inside(3)
        type(viewport_camera),intent(in),optional :: camera
        real(dp) :: a(3),b(3),inward(3),normal(3),eye(3),point(3)
        logical :: perspective

        perspective=.false.
        if(present(camera))perspective=camera%distance>0
        if(perspective)then
            point=view_position(camera,origin)
            a=view_position(camera,first)-point
            b=view_position(camera,second)-point
            inward=view_position(camera,inside)-point
            eye=[0.0_dp,0.0_dp,camera%distance]-point
        else
            a=first-origin
            b=second-origin
            inward=inside-origin
        end if
        normal=[a(2)*b(3)-a(3)*b(2),a(3)*b(1)-a(1)*b(3),a(1)*b(2)-a(2)*b(1)]
        if(perspective)then
            front=dot_product(normal,eye)*dot_product(normal,inward)<0
        else
            front=normal(3)*dot_product(normal,inward)<0
        end if
    end function projected_front

    subroutine append_face(buffer,used,face)
        type(mesh_section_face), allocatable, intent(inout) :: buffer(:)
        integer, intent(inout) :: used
        type(mesh_section_face), intent(in) :: face
        type(mesh_section_face), allocatable :: larger(:)

        if(used==size(buffer))then
            allocate(larger(max(64,2*used)))
            larger(:used)=buffer
            call move_alloc(larger,buffer)
        end if
        used=used+1
        buffer(used)=face
    end subroutine append_face

    pure subroutine mesh_boundary_cells(counts,lower,upper,side,base,step,extent)
        integer, intent(in) :: counts(3),lower(3),upper(3),side
        integer, intent(out) :: base,step(2),extent(2)
        integer :: strides(3),span(3),normal,along,across

        strides=[1,counts(1)-1,product(counts(:2)-1)]
        span=upper-lower
        normal=(side+1)/2
        along=mod(normal,3)+1
        across=mod(normal+1,3)+1
        base=1+sum(lower*strides)
        if(mod(side,2)==0)base=base+(span(normal)-1)*strides(normal)
        step=[strides(along),strides(across)]
        extent=[span(along),span(across)]
    end subroutine mesh_boundary_cells
end module studio_mesh_section
