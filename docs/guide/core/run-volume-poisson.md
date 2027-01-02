title: Verify a three-dimensional Poisson solution
category: Isogeometric analysis

Solve Poisson’s equation on the unit cube with zero values on all six faces. The load changes sign across the middle of each coordinate direction, which makes this a useful test of a volume implementation. If you have worked through the [surface example](run-surface-poisson.html), the new ingredient is integration over physical volume.

## Run the bundled solver

Run the solver from the checkout root. Replace `gnu` with your [compiler environment](../getting-started/build.html#supported-compilers).

```sh
pixi run -e gnu fpm run --features example-core,release --example example-poisson-volume
```

The example starts with six controls per direction. Calling `refine` with `divisions=3` inserts knots at \(1/3\) and \(2/3\) along each axis. The resulting degree-five patch has \(3^3=27\) analysis elements and \(8^3=512\) scalar degrees of freedom. Fixing the coefficients on all six faces leaves \(6^3=216\) interior unknowns.

## See inside the cube

Open `build/poisson_volume_field.vtk` in a VTK viewer. Select the point scalar `u` and apply a **Contour** filter at values `-0.006` and `0.006`. An isosurface joins positions where the computed field has the same value. The outer faces have prescribed value zero, so the interior contours reveal the sign changes.

Each contour occupies four octants. Crossing any midplane reverses the sign.

For a point check, inspect the exported nodes nearest \((0.25,0.25,0.25)\) and \((0.25,0.25,0.75)\). Their values are approximately `+0.0084163` and `−0.0084163`. The export samples 50 positions per direction, so the nearest layers are at \(z=12/49\) and \(37/49\).

The companion file `build/poisson_volume_coefficients.vtk` contains the spline coefficients on the control net. The example attaches them to the cube’s [analysis data](analysis-fields.html). `cube%sample_field` uses the active basis on the original volume, avoiding a dense matrix of 125,000 rows and 512 columns.

## Check the error

Write \(s(t)=\sin(2\pi t)\). The load on the cube is the product \(f(x,y,z)=s(x)s(y)s(z)\). The exact field is \(u_{\mathrm{exact}}=f/(12\pi^2)\), since differentiating twice along each axis contributes \(4\pi^2\) to the eigenvalue of \(-\Delta\).

Typical results at the default precision are

```text
Elements = 27, DOFs = 512, free DOFs = 216
L2 error norm =  2.4921E-06
```

The solver computes an absolute norm over the cube. Each call to `ansatz_element` returns the quadrature data for one element. At point `q`, `basis(:, q)` holds the active basis values, `points(:, q)` gives the physical position, and `dv(q)` includes the integration weight and the volume Jacobian.

```fortran
call cube%ansatz_element(e, basis, gradient, dv, xg=points)
if (.not. cube%err%ok) error stop cube%err%get_message()
do q = 1, size(dv)
    exact = product(sin(wave_number * points(:, q))) / (3.0_rk * wave_number**2)
    error_squared = error_squared + (dot_product(basis(:, q), coefficients(ids, 1)) - exact)**2 * dv(q)
end do
```

Take the square root after accumulating all elements. For a relative norm, divide by the exact norm \(1/(24\sqrt{2}\pi^2)\) on this unit cube.

\[
\lVert u_h-u_{\mathrm{exact}}\rVert_{L^2(\Omega)}
\;\approx\;
\left[\sum_{e,q}
\big(u_h(\mathbf{x}_{eq})-u_{\mathrm{exact}}(\mathbf{x}_{eq})\big)^2
\,dV_{eq}\right]^{1/2}.
\]

Small differences in the final digits can occur across builds. When comparing runs, check the degree, element count, and working precision first. Changing only the 50 × 50 × 50 visualization grid changes the exported samples independently of this quadrature check. [Read the Fortran assembly and error calculation](https://github.com/gha3mi/forcad/blob/main/examples/core/example_poisson_volume.f90).

For a volume solve with an internal interface, [assemble two connected volumes and check the two outward fluxes](solve-two-volumes-poisson.html).
