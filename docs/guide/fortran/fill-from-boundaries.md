title: Fill a block from its boundary patches
category: Construction

Use `fill_boundary` to construct a tensor-product NURBS block from its outer geometry. A surface takes four curves and a volume takes six surfaces. The block interpolates the compatible input boundaries using homogeneous transfinite interpolation.

For a volume, pass the faces in U-min, U-max, V-min, V-max, W-min, W-max order. Each U face runs along V and W, each V face along U and W, and each W face along U and V. All directions increase with their corresponding block parameter.

```fortran
program fill_block
    use forcad, only: rk, nurbs_surface, nurbs_volume
    implicit none
    type(nurbs_volume) :: box, filled
    type(nurbs_surface) :: face(6)
    real(rk) :: t, uvw(3)
    integer :: side

    call box%set_hexahedron([2.0_rk,3.0_rk,4.0_rk],[3,3,3])
    if (.not. box%err%ok) error stop 'Invalid box'
    do side = 1, 6
        t = real(mod(side+1,2), rk)
        face(side) = box%slice((side+1)/2, t)
    end do
    call filled%fill_boundary(face)
    if (.not. filled%err%ok) error stop 'Incompatible boundary faces'
    uvw = [0.25_rk,0.5_rk,0.75_rk]
    print *, norm2(filled%cmp_Xg(uvw)-box%cmp_Xg(uvw))
end program
```

For four curves, order them U-min, U-max, V-min, V-max. The first pair follows increasing V and the second increasing U. Call `surface%fill_boundary(edges)`. Use open clamped boundaries with compatible degrees, knots, and homogeneous weights along each shared direction. Shared corners must coincide, and adjacent volume faces must agree along their whole common edge. A valid fill interpolates the boundaries. For strongly concave shapes, verify the interior before using the block for simulation.
