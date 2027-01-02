title: Multipatch interfaces and conforming meshes
category: Geometry fundamentals

Two patches can touch in space yet still have independent controls, mesh nodes and solution coefficients. An explicit connection describes how their boundaries correspond. Each subsequent operation uses that information for a particular purpose.

## What the model stores

Each member keeps its own control net, weights and knots. The multipatch records the member IDs, sides, orientation and requested continuity of each join.

| Members | Shared boundary | Orientation to check |
| --- | --- | --- |
| Curves | Endpoint | Which end of each curve meets the other |
| Surfaces | Edge | Whether the edge parameters increase in opposite directions |
| Volumes | Face | Which tangential axes correspond, and which are reversed |

For example, `u+` on one surface can meet `u-` on another. If their V directions run oppositely, sample \(j\) on an edge of \(m\) points corresponds to \(m+1-j\) on its neighbor. Matching the two counts alone cannot determine this orientation.

A \(C^0\) connection requires coincident positions along the boundary. For regular surfaces, \(G^1\) requires a common tangent plane. Parametric \(C^1\) additionally matches first derivatives in compatible parameter coordinates. Moving a [shared control](../studio/edit-shared-control.html) or [refining a joined direction](../studio/refine-a-multipatch.html) can therefore change neighboring control nets.

## What the mesh shares

To build a conforming mesh, [sample the members and call `mesh%from_samples`](sample-a-multipatch.html). Each pair of corresponding samples on a join gets the same global node ID. Cell connectivity refers to those IDs.

- Two curves with two and three segments share one endpoint. Their \(3+4\) samples become six nodes.
- Surface grids of \(2\times4\) and \(4\times4\) cells share five edge nodes. Their 24 quads use \(15+25-5=35\) nodes.
- A volume face with \(m\times n\) cells shares \((m+1)(n+1)\) nodes. A swap of tangential axes requires \(n\times m\) cells on the other side. The two counts normal to the face remain independent.

Synchronizing counts propagates the larger requested count through corresponding tangential directions. Check that the mapped positions agree too. Equal counts cannot repair an incorrect side, reversal or geometric gap. Studio uses this same numbering when [generating a conforming mesh](../studio/mesh-a-multipatch.html) and [exporting its construction to Fortran](../studio/export-fortran.html).

## What an analysis shares

In scalar isogeometric analysis the unknowns are coefficients of the solution field. On matching clamped boundaries with compatible trace bases and weights, `%elements(shared=.true.)` supplies common IDs for corresponding coefficients. The numerical field then has the same value on either side of the join.

The outward normals of adjacent domains point in opposite directions. For a smooth field and equal material properties, the two outward fluxes should sum to zero. The [two-volume Poisson problem](solve-two-volumes-poisson.html) checks both field values and integrated fluxes. A [shared-face sensitivity](shared-face-volume-sensitivity.html) illustrates how a geometry change contributes on both sides.

## Why the counts differ

Two trilinear cubes have eight controls each. Joining a full face identifies four pairs of coefficients, giving \(8+8-4=12\) independent scalar coefficients before imposing boundary conditions. Sampling each axis with \(n\) cells produces \(2n^3\) hexes and \(2(n+1)^3-(n+1)^2\) mesh nodes.

| Cells per axis of each cube | Total hexes | Distinct mesh nodes | Scalar coefficients |
| ---: | ---: | ---: | ---: |
| 1 | 2 | 12 | 12 |
| 2 | 16 | 45 | 12 |
| 4 | 128 | 225 | 12 |

Increase the sampling density for a finer exported mesh. [Refine the spline space](refine-a-patch.html) for more independent field coefficients.
