title: Fill a block from its boundary patches
category: Construction

Use `fill_matched_checked` to fill four open curves with a NURBS surface or six open surfaces with a NURBS volume. The boundaries can lie in any orientation. ForCAD identifies their sides from shared corners, aligns the parameter directions and matches degrees and knots on copies before building the patch. Each output parameter spans zero to one.

This example reverses one face, refines another and supplies the six faces out of order. The third input sets U-min. Its two increasing directions define V and W for the resulting volume.

```fortran
program fill_block
    use forcad, only: rk, nurbs_surface, nurbs_volume, fill_matched_checked
    implicit none
    type(nurbs_volume) :: box, filled
    type(nurbs_surface) :: face(6), input(6)
    real(rk), parameter :: uvw(3) = [0.25_rk,0.5_rk,0.75_rk]
    integer :: side, source(6), axes(2,6)
    character(:), allocatable :: error

    call box%set_hexahedron([2.0_rk,3.0_rk,4.0_rk],[3,3,3])
    do side = 1, 6
        face(side) = box%slice((side+1)/2, real(mod(side+1,2),rk))
    end do
    face(4) = face(4)%reverse(2)
    call face(6)%insert_knots(1,[0.37_rk],[1])
    input = face([4,3,1,6,2,5])

    call fill_matched_checked(input,filled,error,anchor=3,side_sources=source,side_axes=axes)
    if (len(error)>0) error stop error
    print *, source
    print *, norm2(filled%cmp_Xg(uvw)-box%cmp_Xg(uvw))
end program
```

`source` lists the input used for U-min, U-max, V-min, V-max, W-min and W-max. A column of `axes` gives the original parameter directions of that face in its new order. For example, `[2,-1]` means that the first direction follows the original V and the second follows decreasing U. For a surface fill, use four source indices and one signed direction per edge.

All inputs must have open, clamped parameter directions. Shared corners must coincide, and adjacent volume faces must agree along their whole common edge, including the relative NURBS weights. For strongly concave shapes, check the interior before using the block for simulation.

When sides are already ordered and oriented, pass `auto_arrange=.false.` to match their spline spaces in the supplied order. For compatible bases, the shorter `filled%fill_boundary(face)` also accepts ordered inputs. U faces run along V and W, V faces along U and W, and W faces along U and V. For a surface, the two U edges run along V and the two V edges along U.

[Fill boundaries in ForCAD Studio](../how-to/fill-boundaries.html)
