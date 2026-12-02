<h1><img src="logo/logo.png" alt="ForCAD" width="320"></h1>

[![ForCAD v1.0.0](https://img.shields.io/badge/ForCAD-v1.0.0-336d91)](https://github.com/gha3mi/forcad/releases/tag/v1.0.0)
[![Build and tests](https://github.com/gha3mi/forcad/actions/workflows/CI-CD.yml/badge.svg)](https://github.com/gha3mi/forcad/actions/workflows/CI-CD.yml)
[![Documentation](https://img.shields.io/badge/docs-FORD-336d91)](https://gha3mi.github.io/forcad/)
[![License](https://img.shields.io/badge/license-BSD--3--Clause-blue)](LICENSE)
[![DOI](https://zenodo.org/badge/778032800.svg)](https://doi.org/10.5281/zenodo.10904447)

**Model NURBS geometry, generate structured meshes, and use the same spline basis for analysis.** Build curves, surfaces, and volumes with the Fortran library or work interactively in ForCAD Studio. Studio can export an editable project as a Fortran program that rebuilds its geometry, patch connections, and meshes.

[Documentation](https://gha3mi.github.io/forcad/) · [First Fortran curve](https://gha3mi.github.io/forcad/page/tutorials/first-curve.html) · [First Studio mesh](https://gha3mi.github.io/forcad/page/tutorials/first-mesh.html) · [API reference](https://gha3mi.github.io/forcad/page/reference/api.html)

## Studio examples

Open any example from **Home → Samples** in ForCAD Studio, or select its preview below to get the project. Mesh counts run from coarse to fine.

<table>
<tr>
<td width="50%" valign="top">
<a href="example/studio/chess.fcad"><img src="docs/images/chess.webp" alt="A chessboard with two sets of solid NURBS pieces." width="480" height="300"><br><strong>Chess</strong></a><br>
A board and pieces assembled from NURBS volumes.
</td>
<td width="50%" valign="top">
<a href="example/studio/head.fcad"><img src="docs/images/head.webp" alt="Two views of a head modeled with freeform patches." width="480" height="300"><br><strong>Head</strong></a><br>
A portrait assembled from freeform surface patches.
</td>
</tr>
<tr>
<td width="50%" valign="top">
<a href="example/studio/plate.fcad"><img src="docs/images/plate.gif" alt="Structured quads follow bends, holes and slots in a formed plate." width="480" height="300"><br><strong>Plate</strong></a><br>
Four bends, six holes and three slots in a sheet midsurface. The finest mesh has 9 864 quads.
</td>
<td width="50%" valign="top">
<a href="example/studio/bracket.fcad"><img src="docs/images/bracket.gif" alt="A saddle bracket and three conforming hex meshes." width="480" height="300"><br><strong>Bracket</strong></a><br>
A chamfered bore, a freeform opening and an inclined passage share one 31 590-cell hex mesh.
</td>
</tr>
<tr>
<td width="50%" valign="top">
<a href="example/studio/gear.fcad"><img src="docs/images/gear.gif" alt="The annular blank grows, 24 spiral teeth are added, and three hex meshes follow." width="480" height="300"><br><strong>Gear</strong></a><br>
A hypoid ring gear with 24 spiral teeth, an 18 mm shaft offset and illustrative tooth flanks.<br>Hexes &nbsp; 2 832 → 22 656 → 76 464
</td>
<td width="50%" valign="top">
<a href="example/studio/pipe.fcad"><img src="docs/images/pipe.gif" alt="A control lattice bends a hollow pipe in two planes before meshing." width="480" height="300"><br><strong>Pipe</strong></a><br>
An editable NURBS control lattice bends a pipe in two planes. Its final mesh has 14 400 hexes.
</td>
</tr>
<tr>
<td width="50%" valign="top">
<a href="example/studio/airfoil.fcad"><img src="docs/images/airfoil.gif" alt="Successive rings form the domain around one airfoil, followed by coarse, medium and fine quadrilateral meshes." width="480" height="300"><br><strong>Airfoil</strong></a><br>
A structured grid wraps around a cambered airfoil and expands to a rounded outer boundary.<br>Quads &nbsp; 1 498 → 5 992 → 13 482
</td>
<td width="50%" valign="top">
<a href="example/studio/nozzle.fcad"><img src="docs/images/nozzle.gif" alt="The passage forms around three swept guide vanes and a lobed centerbody, followed by three hex meshes." width="480" height="300"><br><strong>Nozzle</strong></a><br>
Three swept guide vanes turn the passage around a shaped centerbody toward a six-lobed outlet.<br>Hexes &nbsp; 3 456 → 27 648 → 93 312
</td>
</tr>
<tr>
<td width="50%" valign="top">
<a href="example/studio/joint.fcad"><img src="docs/images/joint.gif" alt="Rolled steel beams meet a stiffened column. The hex mesh follows the flange cutbacks, round root fillets and six end-plate holes." width="480" height="300"><br><strong>Joint</strong></a><br>
Three IPE 300 beams meet an HE 300 B column. The mesh follows the root fillets, flange cutbacks and six end-plate holes.<br>Hexes &nbsp; 3 778 → 7 243 → 19 418
</td>
<td width="50%" valign="top">
<a href="example/studio/frame.fcad"><img src="docs/images/frame.gif" alt="A two-storey steel frame is assembled from base plates, columns, girders, joists and diagonal braces before three hex meshes appear." width="480" height="300"><br><strong>Frame</strong></a><br>
Girders, joists and diagonal braces connect nine columns across four bays and two storeys.<br>Hexes &nbsp; 3 597 → 28 776 → 97 119
</td>
</tr>
</table>

## Start ForCAD Studio

Install [Pixi](https://pixi.sh/). On macOS and Windows, complete the [platform setup](https://gha3mi.github.io/forcad/page/reference/build.html#platform-prerequisites).

```sh
git clone --branch v1.0.0 https://github.com/gha3mi/forcad.git
cd forcad
```

From the ForCAD folder, run the launch command for a compiler supported on your platform.

| Compiler | Linux x86-64 | macOS Intel / Apple silicon | Windows x64 | Launch ForCAD Studio |
| --- | :---: | :---: | :---: | --- |
| GNU Fortran | ✓ | ✓ | — | `pixi run -e gnu fpm run --profile release` |
| Intel ifx | ✓ | — | ✓ | `pixi run -e intel fpm run --profile release` |
| LLVM Flang | ✓ | — | ✓ | `pixi run -e flang fpm run --profile release` |

The first launch installs the environment and builds Studio. The [build reference](https://gha3mi.github.io/forcad/page/reference/build.html) lists tested combinations, locked compiler versions, and debug commands.

## Use ForCAD in Fortran

Add ForCAD v1.0.0 to your project's `fpm.toml`.

```toml
[dependencies]
forcad = { git = "https://github.com/gha3mi/forcad.git", tag = "v1.0.0" }
```

To evaluate a NURBS curve from your own data, supply a knot vector, one row of coordinates per control point, and one weight per row. This function returns the coordinates at parameter `u`.

```fortran
function point_on_curve(knots, control_points, weights, u) result(point)
    use forcad, only: nurbs_curve, rk
    implicit none
    real(rk), intent(in) :: knots(:), control_points(:,:), weights(:), u
    real(rk), allocatable :: point(:)
    type(nurbs_curve) :: curve

    call curve%set(knots, control_points, weights)
    if (.not. curve%err%ok) error stop "Invalid curve data"
    point = curve%cmp_Xg(u)
end function point_on_curve
```

Place the function inside a program or module. For a runnable program with example inputs, see [Evaluate your first NURBS curve](https://gha3mi.github.io/forcad/page/tutorials/first-curve.html).

**Dependencies.** ForCAD uses OpenMP, [forIGES](https://github.com/rweed/forIGES) for IGES exchange, and [fordebug](https://github.com/gha3mi/fordebug) for diagnostics. ForCAD Studio uses Qt 6 and [qt-fortran](https://github.com/jacobwilliams/qt-fortran).

## Precision configuration

Use `real(rk)` for geometry. Choose at most one flag supported by your compiler. Studio requires the default double precision.

| Preprocessor flag | Fortran kind | Precision |
| --- | --- | --- |
| `REAL32` | `selected_real_kind(6)` | Single |
| `REAL64` (default) | `selected_real_kind(15)` | Double |
| `REALXDP` | `selected_real_kind(18)` | Extended |
| `REAL128` | `selected_real_kind(33)` | Quadruple |

## Explore the features

| Task | What you can do |
| --- | --- |
| [Build geometry](https://gha3mi.github.io/forcad/page/fortran/index.html) | Start with primitives, define Bézier, B-spline or NURBS patches from control points, or fit splines to measured data in Fortran. Extrude, revolve, sweep and loft profiles. |
| [Edit and refine patches](https://gha3mi.github.io/forcad/page/reference/studio-fortran.html) | Move control points, adjust weights, insert or remove knots, and raise or lower the degree. Split a patch or extract a face, section or parameter range. |
| [Transform and deform](https://gha3mi.github.io/forcad/page/how-to/free-form-deformation.html) | Move, rotate or scale geometry. Bend a patch or a whole assembly with an editable NURBS control lattice. |
| [Connect patches](https://gha3mi.github.io/forcad/page/explanation/multipatch.html) | Join curve ends, surface edges or volume faces. Check interface continuity and preserve tangent continuity when editing shared controls. |
| [Generate structured meshes](https://gha3mi.github.io/forcad/page/how-to/mesh-a-multipatch.html) | Generate line, quadrilateral and hexahedral cells by count or target size. Match nodes across joined volume faces and inspect interior cells in Studio. |
| [Inspect and measure](https://gha3mi.github.io/forcad/page/reference/studio-fortran.html) | Explore parameter domains and basis plots, find closest points, and measure curve length, surface area or solid volume. |
| [Isogeometric analysis](https://gha3mi.github.io/forcad/page/iga/index.html) | Use basis values, physical gradients and quadrature weights to assemble systems in Fortran with shared degrees of freedom across patches. |
| [Shape sensitivity](https://gha3mi.github.io/forcad/page/fortran/shared-face-volume-sensitivity.html) | Compute how lengths, areas and volumes respond to changes in control positions or weights, including controls shared by adjacent patches. |
| [Save and exchange models](https://gha3mi.github.io/forcad/page/reference/file-formats.html) | Work in FCAD project tabs with Undo and Redo. Exchange IGES curves and surfaces, export VTK geometry or meshes, or rebuild a project from generated Fortran code. |
| [AI Assistant](https://gha3mi.github.io/forcad/page/assistant/index.html) | Ask an agent to build geometry from dimensions or reference images, edit the model, or generate a mesh. Review proposed edits or coordinate a team of agents. |

[Report an issue](https://github.com/gha3mi/forcad/issues) · [Cite ForCAD](https://doi.org/10.5281/zenodo.10904447) · [BSD 3-Clause License](LICENSE)
