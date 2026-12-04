title: Round or chamfer a profile corner
category: Construction

Select an interior control index of a planar degree-one NURBS polyline with clamped ends. A fillet replaces the corner by an exact circular arc tangent to both incident segments. A chamfer trims the same distance along both segments and connects their endpoints by a straight line.

```fortran
program finish_corner
    use forcad, only: rk, nurbs_curve, fillet_corner, chamfer_corner
    implicit none
    type(nurbs_curve) :: profile, rounded, beveled
    real(rk) :: vertices(3,2)

    vertices(1,:) = [0.0_rk,0.0_rk]
    vertices(2,:) = [2.0_rk,0.0_rk]
    vertices(3,:) = [2.0_rk,2.0_rk]
    call profile%set([0.0_rk,0.0_rk,0.5_rk,1.0_rk,1.0_rk],vertices,degree=1)
    rounded = fillet_corner(profile, corner=2, radius=0.25_rk)
    beveled = chamfer_corner(profile, corner=2, distance=0.25_rk)
    if (.not. rounded%err%ok .or. .not. beveled%err%ok) error stop 'Corner size does not fit'
end program
```

Each result is a separate curve with one parameter span per straight segment or arc on `[0,1]`. The source keeps its original parameterization. Both incident segments must have positive remaining length. The fillet operation accepts straight incident segments on a degree-one profile.
