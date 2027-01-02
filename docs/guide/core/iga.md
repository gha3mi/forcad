title: Isogeometric analysis
category: Isogeometric analysis

Isogeometric analysis (IGA) uses the [spline basis](spline-geometry.html) of the geometry to approximate a field. In the scalar problems below, the control points \(\mathbf P_i\) describe the domain and the coefficients \(c_i\) are the unknowns.

\[
\mathbf x(\boldsymbol\xi)=\sum_i R_i(\boldsymbol\xi)\mathbf P_i,
\qquad u_h(\boldsymbol\xi)=\sum_i R_i(\boldsymbol\xi)c_i .
\]

An interior coefficient generally differs from the field value at its control point. Evaluate the basis and form the weighted sum to recover the field.

## Run a bundled solver

| Problem | Analytical check | Discretization |
| --- | --- | --- |
| [Unit square](run-surface-poisson.html) | Four alternating lobes, zero field along both midlines | 64 elements, 225 free coefficients |
| [Unit cube](run-volume-poisson.html) | Eight alternating lobes, zero field on all six faces | 27 elements, 216 free coefficients |

## Assemble your own system

For \(-\Delta u=f\) with homogeneous Dirichlet conditions, multiply by a test function that vanishes on the boundary and integrate by parts. Taking the free basis functions as tests gives \(K\mathbf c=\mathbf F\) with

\[
K_{ij}=\int_\Omega\nabla R_i\cdot\nabla R_j\,d\Omega,
\qquad F_i=\int_\Omega R_i f\,d\Omega .
\]

Compute these integrals element by element, add each contribution at its global coefficient IDs, then solve for the free entries. ForCAD supplies the basis and geometry terms. The examples demonstrate boundary conditions, assembly and solution in Fortran.

| Start with | What to verify |
| --- | --- |
| [One quadratic interval](solve-poisson.html) | The single free coefficient is \(1/2\) and the midpoint field is \(1/4\). |
| [Two bilinear surfaces](share-interface-dofs.html) | A shared edge leaves six independent coefficients before constraints. |
| [Poisson on two surfaces](solve-two-patch-poisson.html) | The field agrees at the seam. Compare physical derivatives on patches of different widths. |
| [Poisson on two volumes](solve-two-volumes-poisson.html) | The two integrated outward fluxes cancel on the shared face. |

## Element data

An element is a product of nonzero knot spans. A row of `%elements()` gives [active control IDs](control-ids-on-a-knot-span.html). For each quadrature point, `%ansatz_element` returns basis values, physical gradients and an integration weight that already includes the geometry factor. [Integrate a surface field](integrate-a-surface-field.html) to check this convention before assembling a system.

Use [shared IDs](multipatch.html#what-an-analysis-shares) for compatible interfaces. Changing the grid sent to VTK changes only the exported samples. Spline refinement changes the approximation space, while [quadrature order](accuracy.html#validate-a-map-and-its-integrals) controls the integration accuracy.

To inspect the basis interactively, [probe a volume in Studio](../getting-started/explore-studio.html#inspect-a-volume-patch).
