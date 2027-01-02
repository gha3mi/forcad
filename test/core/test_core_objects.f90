module test_core_objects
    use forcad_core, only: rk, curve, surface, volume, frame_t => frame, transform, mesh, multipatch_surface, &
        connection_t => connection, iges_reader, diagnostic, splines
    use forunittest, only: unit_tests
    implicit none(type, external)
    private
    integer, parameter, public :: objects_checks = 23
    public :: run_objects_tests
contains

    subroutine run_objects_tests(ut,ti,directory)
        type(unit_tests),intent(inout) :: ut
        integer,intent(inout) :: ti
        character(*),intent(in) :: directory
        type(transform) :: placement,back
        type(frame_t) :: plane
        type(curve) :: line,copy,path
        type(surface) :: face,restored
        type(volume) :: solid
        type(multipatch_surface) :: group
        type(connection_t) :: join
        type(mesh) :: grid
        type(iges_reader) :: file
        type(diagnostic) :: issue
        real(rk),parameter :: tol=500*epsilon(1.0_rk)
        character(:),allocatable :: error
        real(rk) :: xyz(3),normal(3),tangent(3),ratio,jacobian,polygon(3,12)
        integer,allocatable :: nodes(:,:),owners(:)
        integer :: i,count
        logical :: ok,exists

        block
            real(rk), parameter :: center(3) = [2.0_rk, -1.0_rk, 4.0_rk]
            real(rk), parameter :: knot(5) = [0.0_rk, 0.0_rk, 1.0_rk, 2.0_rk, 2.0_rk]
            real(rk), allocatable :: second(:)

            call line%half_circle(center, 3.0_rk)
            call check('Semicircle uses its geometric radius', &
                maxval(abs(line%evaluate(0.5_rk) - [2.0_rk, 2.0_rk, 4.0_rk])) < tol)
            call face%half_ring(center, 3.0_rk, 5.0_rk)
            call check('Half-annulus starts on the inner radius', &
                maxval(abs(face%evaluate([0.0_rk, 0.0_rk]) - [5.0_rk, -1.0_rk, 4.0_rk])) < tol)
            call solid%half_ring(center, 3.0_rk, 5.0_rk, 4.0_rk)
            call check('Half-ring extrusion reaches the outer radius at full height', &
                maxval(abs(solid%evaluate([0.0_rk, 1.0_rk, 1.0_rk]) - [7.0_rk, -1.0_rk, 8.0_rk])) < tol)
            call splines%curve_basis(0.5_rk, knot, 1, 3, elem=[1, 2], wc=[1.0_rk, 2.0_rk], d2tgc=second)
            call check('Local rational second derivatives without values or gradients', &
                maxval(abs(second - [32.0_rk, -32.0_rk] / 27.0_rk)) < tol)
        end block

        placement%linear(1,2)=0.3_rk
        placement%linear(2,2)=2
        placement%pivot=[1,2,3]
        placement%offset=[4,5,6]
        xyz=[9,2,1]
        call placement%inverse(back,ok)
        call check('Inverse affine restores the pivoted point',ok.and.maxval(abs(back%point(placement%point(xyz))-xyz))<tol)
        tangent=placement%vector([0,1,0]*1.0_rk)
        call placement%normal([1,0,0]*1.0_rk,normal,ok)
        call check('Dual normal under shear',ok.and.abs(dot_product(tangent,normal))<tol.and.abs(norm2(normal)-1)<tol)
        placement%linear(:,2)=0
        call placement%inverse(back,ok)
        call check('Singular transform has no inverse',.not.ok)

        call face%rectangle([2,4]*1.0_rk,[2,2])
        do i=1,3
            call group%add_patch(face)
            call face%transform(offset=[2,0,0]*1.0_rk)
        end do
        call group%connect(1,'u_max',2,'u_min')
        call group%connect(2,'u_max',3,'u_min')
        call group%remove_patch(4)
        call check('Invalid erase keeps joins',.not.group%err%ok.and.group%connection_count()==2)
        call group%remove_patch(1)
        join=group%connection(1)
        ok=group%is_valid(tol)
        call check('Erase drops incident joins and remaps others',ok.and.group%connection_count()==1.and. &
            join%patch_id_a()==1.and.join%patch_id_b()==2)
        call group%disconnect(1)
        call check('Disconnect preserves members',group%err%ok.and.group%connection_count()==0.and.group%patch_count()==2)

        call plane%define([3,5,7]*1.0_rk,[1,0,0]*1.0_rk,[0,1,1]*1.0_rk,ok)
        call solid%box([2,4,10]*1.0_rk,[2,2,2],frame=plane)
        call grid%generate(solid,[3,4,2],ok)
        call grid%quality(2,jacobian,ratio,ok)
        call check('Tilted hex has orthogonal edges',ok.and.abs(jacobian-1)<tol.and.abs(ratio-0.1_rk)<tol)
        call grid%section(2,plane,5.0_rk,polygon,count,ok)
        call check('Tilted section at five units',ok.and.count==4.and. &
            maxval(abs(matmul(plane%axes(:,3),polygon(:,:4))-dot_product(plane%origin,plane%axes(:,3))-5))<tol)
        call grid%boundary(2,nodes,owners,ok)
        call check('Structured side keeps cell IDs',ok.and.all(shape(nodes)==[3,4]).and.all(owners==[2,4,6]))
        call grid%export(directory//'object.vtk',issue)
        inquire(file=directory//'object.vtk',exist=exists)
        call check('Mesh exports native hexes',exists.and.issue%ok)

        call line%define(reshape([1,2,3,4,5,6]*1.0_rk,[2,3]))
        ! A rejected replacement must leave both the old net and its cache intact.
        call line%sample(5)
        call line%arc(plane,-1.0_rk,0.0_rk,1.0_rk,error)
        ok=.not.line%err%ok.and.line%err%get_code()==1296.and.len(error)>0
        call line%err%reset()
        call check('Invalid arc preserves curve',ok.and.line%control_count()==2.and.line%sample_count()==5)
        call face%sample(counts=[3, 4])
        call face%loft([line])
        ok=.not.face%err%ok
        call face%err%reset()
        call check('Invalid loft preserves surface',ok.and.all(face%control_count()==2).and.all(face%sample_count()==[3,4]))
        call solid%extrude(face,[0,0,0]*1.0_rk)
        ok=.not.solid%err%ok
        call solid%err%reset()
        call check('Invalid extrusion preserves volume',ok.and.all(solid%control_count()==2).and.all(solid%sample_count()==[3,4,2]))

        ! A valid profile and path can still generate invalid product weights.
        call path%define(points=reshape([0,2,1,3]*1.0_rk,[2,2]),weights=[tiny(1.0_rk),1.0_rk])
        call face%sweep(path,path)
        ok=.not.face%err%ok.and.face%err%get_code()==1003
        call face%err%reset()
        call check('Underflow in product weights preserves sampled surface',ok.and.all(face%sample_count()==[3,4]))
        call path%define(points=reshape([0,2,1,3]*1.0_rk,[2,2]),weights=[1,2]*1.0_rk)
        call solid%sweep(face,path,origin=[0,1,-5]*1.0_rk)
        ok=solid%err%ok.and.all(solid%control_count()==2).and.all(solid%sample_count()==0)
        if(ok)ok=all(solid%stored_weights()==[1,1,1,1,2,2,2,2]*1.0_rk)
        if(ok)ok=maxval(abs(solid%evaluate([0,0,1]*1.0_rk)-[8,2,5]*1.0_rk))<tol
        call check('Weighted sweep extends a 2D path and replaces the old cache',ok)

        ! The last layer and control must survive a partial work block.
        call restored%rectangle([2,4]*1.0_rk,[17,9])
        call solid%revolve(restored,[0,0,0]*1.0_rk,[0,0,1]*1.0_rk,-acos(-1.0_rk))
        ok=solid%err%ok.and.all(solid%control_count()==[17,9,5])
        if(ok)ok=maxval(abs(solid%evaluate([1,1,1]*1.0_rk)-[-2,-4,0]*1.0_rk))<tol
        call check('Revolving a rectangular net through two negative arcs',ok)

        call line%export_iges(directory//'line.iges')
        call file%open(directory//'line.iges',issue)
        call file%import(1,copy,ok,issue)
        if(ok)ok=maxval(abs(copy%control_points()-line%control_points()))<tol
        call check('Import IGES curve through Core',ok.and.issue%ok)
        call face%export_iges(directory//'face.iges')
        call file%open(directory//'face.iges',issue)
        call file%import(1,restored,ok,issue)
        if(ok)ok=maxval(abs(restored%control_points()-face%control_points()))<tol
        call check('Import IGES surface through Core',ok.and.issue%ok)
        call file%import(1,copy,ok,issue)
        call check('Wrong IGES entity preserves destination',.not.ok.and..not.issue%ok.and.copy%control_count()==2)
    contains
        subroutine check(name,passed)
            character(*), intent(in) :: name
            logical, intent(in) :: passed
            call ut%test(ti)%check(name=name,group='core_objects',res=passed,expected=.true.)
            ti=ti+1
        end subroutine check
    end subroutine run_objects_tests
end module
