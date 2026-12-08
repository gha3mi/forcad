program core_smoke
    use forcad, only: rk,nurbs_curve,nurbs_surface,nurbs_volume,extrude, &
        check_hex_grid_quality,hex_grid_ok,hex_grid_invalid,hex_grid_low_quality
    implicit none(type,external)

    type(nurbs_curve) :: curve
    type(nurbs_surface) :: surface
    type(nurbs_volume) :: block
    real(rk),allocatable :: point(:),nodes(:,:)
    integer,allocatable :: cells(:,:)
    real(rk),parameter :: threshold=1.0e-8_rk,tolerance=128.0_rk*epsilon(1.0_rk)
    integer :: status,cell

    call curve%set(knot=[0.0_rk,0.0_rk,1.0_rk,1.0_rk],degree=1, &
        Xc=reshape([0.0_rk,2.0_rk,0.0_rk,0.0_rk,0.0_rk,0.0_rk],[2,3]))
    if(.not.curve%err%ok)error stop 'Headless core: curve construction failed'
    surface=extrude(curve,[0.0_rk,1.0_rk,0.0_rk])
    if(.not.surface%err%ok)error stop 'Headless core: extrusion failed'
    point=surface%cmp_Xg([0.5_rk,0.5_rk])
    if(size(point)/=3)error stop 'Headless core: unexpected extrusion rank'
    if(any(abs(point-[1.0_rk,0.5_rk,0.0_rk])>tolerance))error stop 'Headless core: unexpected extrusion coordinates'

    call block%set_hexahedron([1.0_rk,1.0_rk,1.0_rk],[2,2,2])
    call block%create(res1=3,res2=3,res3=3)
    if(.not.block%err%ok)error stop 'Headless core: block sampling failed'
    nodes=block%get_Xg()
    cells=block%cmp_elem_Xg_vis()
    if(any(shape(nodes)/=[27,3]).or.any(shape(cells)/=[8,8]))error stop 'Headless core: unexpected block grid'
    call check_hex_grid_quality(nodes,cells,threshold,status,cell)
    if(status/=hex_grid_ok.or.cell/=0)error stop 'Headless core: valid grid rejected'

    nodes(:,3)=0.0_rk
    call check_hex_grid_quality(nodes,cells,threshold,status,cell)
    if(status/=hex_grid_low_quality.or.cell/=1)error stop 'Headless core: flat grid accepted'
    cells(1,1)=0
    call check_hex_grid_quality(nodes,cells,threshold,status,cell)
    if(status/=hex_grid_invalid.or.cell/=0)error stop 'Headless core: invalid connectivity accepted'
end program core_smoke
