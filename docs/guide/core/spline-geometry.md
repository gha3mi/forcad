title: NURBS geometry and parameter space
category: Geometry fundamentals

A patch is a function \(\mathbf x(\boldsymbol\xi)\). Its input specifies a location in the spline domain. Its output gives coordinates in physical space. This distinction matters whenever you measure, transform or mesh a patch.

## Two coordinate systems

| Patch | Parameters | First derivatives | Sampled cells |
| --- | --- | --- | --- |
| `curve` | \(u\) | One tangent | Segments |
| `surface` | \(u,v\) | Two tangents | Quadrilaterals |
| `volume` | \(u,v,w\) | Three Jacobian columns | Hexahedra |

The number of parameter directions is the **parametric rank**. A spatial curve still has rank one. Its point and tangent each have three physical components. A parameter increment of \(0.1\) generally gives different physical distances at different locations.

In Studio, **Parameter Space** labels these directions **U**, **V** and **W**. The Inspector converts a normalized probe \(\hat u\) to the active knot interval \([a,b]\) by

\[
u=a+(b-a)\hat u.
\]

For example, the middle probe on \([2,6]\) evaluates at 4. To evaluate the same point in Core, pass the actual parameter to `%evaluate`. Use `%sample` when you need a reusable grid of points.

## What a control point changes

For a degree-\(p\) non-uniform rational B-spline (NURBS) curve, \(N_{i,p}\) is the polynomial basis, \(w_i\) is the weight and \(\mathbf P_i\) is the control point. The rational basis \(R_i\) and position are

\[
R_i(u)=\frac{w_i N_{i,p}(u)}{\sum_j w_j N_{j,p}(u)},
\qquad \mathbf x(u)=\sum_i R_i(u)\,\mathbf P_i .
\]

With positive weights the coefficients are nonnegative and sum to one. Equal weights recover the polynomial B-spline. Multiplying all weights by any positive constant leaves the geometry unchanged.

Moving one control by \(\Delta\mathbf P_i\) moves the evaluated point by \(R_i\Delta\mathbf P_i\) if the weights stay fixed. Raising its weight draws the curve toward that control wherever the basis is active. Try [changing one weight](change-curve-weight.html) or [evaluating the rational basis on a quarter circle](evaluate-rational-basis.html).

For a surface, form the product \(N_{i,p}(u)N_{j,q}(v)\) before weighting and normalizing. A volume adds a third factor. In a flattened Core control array, U varies fastest. With one-based indices the row for \((i,j,k)\) is

\[
i+n_u\left((j-1)+n_v(k-1)\right).
\]

Here \(n_u,n_v\) are counts of controls. For a surface set \(k=1\). See [Move a volume control point](move-volume-control.html).

## Knots and smoothness

A degree-\(p\) basis with \(n\) controls has \(n+p+1\) knots counting repetitions. Its order is \(p+1\). With one-based knot indices its active interval is \([U_{p+1},U_{n+1}]\). Each **nonzero** span has at most \(p+1\) contributing basis functions in this direction.

An interior knot repeated \(s\) times guarantees at least \(C^{p-s}\) continuity for \(1\le s\le p\). A cubic basis with a simple knot is twice continuously differentiable there. Doubling the knot still guarantees a continuous first derivative. [Inserting a knot](insert-a-knot.html) preserves the current shape while giving subsequent edits more freedom.

In Studio, **Basis Functions** varies the selected parameter while holding the others at the probe position. [Inspect the parameter cube and basis plot](../getting-started/explore-studio.html#inspect-a-volume-patch).

## Working frames

A working frame locates physical geometry. Its origin is \(\mathbf o\) and the columns of \(Q\) are its orthonormal axes in world coordinates. Positions include the origin. Displacements and derivatives use the axes alone.

\[
\mathbf x_\mathrm{world}=\mathbf o+Q\mathbf x_\mathrm{local},
\qquad \Delta\mathbf x_\mathrm{world}=Q\Delta\mathbf x_\mathrm{local}.
\]

The inverse for a position is \(Q^\mathsf{T}(\mathbf x_\mathrm{world}-\mathbf o)\). For example, take axes \((1,0,0)\), \((0,0.8,0.6)\) and \((0,-0.6,0.8)\). A 5 mm move along local Z gives \((0,-3,4)\) mm in world coordinates. Its length stays 5 mm for any origin. The patch can still have an arbitrary parameterization in this frame.

Use `frame%measure_displacement` to recover local components from two world positions, or [resolve a transform in a frame](transform-a-patch.html) to place an entire part. [Study a tilted solid](study-design.html) for a numerical example.

For the mathematical definitions, see [*The NURBS Book*](https://doi.org/10.1007/978-3-642-97385-7).
