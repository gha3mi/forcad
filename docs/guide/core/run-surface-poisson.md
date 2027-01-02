title: Reproduce a two-dimensional Poisson solution
category: Isogeometric analysis

Run the bundled Fortran solver on the unit square and verify the computed scalar field against an exact solution. The square has zero field values on all four sides and a load that changes sign in each direction.

\[
\begin{aligned}
-\Delta u &= \sin(2\pi x)\sin(2\pi y),\\
u_{\mathrm{exact}}(x,y) &= \frac{\sin(2\pi x)\sin(2\pi y)}{8\pi^2}.
\end{aligned}
\]

Each second derivative multiplies the field by \(-4\pi^2\). The two terms in the Laplacian explain the denominator \(8\pi^2\). At \((1/4,1/4)\) the exact field is approximately \(+0.0126651\). At \((1/4,3/4)\) it has the same magnitude with the opposite sign.

## Run the example

Run the solver from the checkout root. Replace `gnu` with your [compiler environment](../getting-started/build.html#supported-compilers).

```sh
pixi run -e gnu fpm run --features example-core,release --example example-poisson-surface
```

The program refines a degree-nine patch into eight knot spans per direction. The resulting 17 × 17 control net has 289 scalar degrees of freedom. Fixing the outer row of controls along each edge leaves 225 interior unknowns.

Typical results at the default precision are

```text
Elements = 64, DOFs = 289, free DOFs = 225
L2 error norm =  2.6661E-11
```

The solver estimates \(\lVert u_h-u_{\mathrm{exact}}\rVert_{L^2}\) by quadrature. The last digits may vary across compilers.

## Inspect the field

Open `build/poisson_surface_field.vtk` in a VTK viewer and select the point scalar `u`. The field vanishes along the outer boundary and both midlines. The lower-left and upper-right quadrants are positive. The other two are negative.

The companion file `build/poisson_surface_coefficients.vtk` stores solution coefficients on the control net. In the [example source](https://github.com/gha3mi/forcad/blob/main/examples/core/example_poisson_surface.f90), `square%analysis` supplies the coefficient numbering. `square%sample_field` evaluates the [result field](analysis-fields.html) on the original patch.
