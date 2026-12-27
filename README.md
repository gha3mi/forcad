<h1><img src="logo/logo.png" alt="ForCAD" width="320"></h1>

[![ForCAD v1.2.0](https://img.shields.io/badge/ForCAD-v1.2.0-336d91)](https://github.com/gha3mi/forcad/tree/v1.2.0)
[![Build and tests](https://github.com/gha3mi/forcad/actions/workflows/CI-CD.yml/badge.svg)](https://github.com/gha3mi/forcad/actions/workflows/CI-CD.yml)
[![Documentation](https://img.shields.io/badge/docs-FORD-336d91)](https://gha3mi.github.io/forcad/)
[![License](https://img.shields.io/badge/license-BSD--3--Clause-blue)](LICENSE)
[![DOI](https://zenodo.org/badge/778032800.svg)](https://doi.org/10.5281/zenodo.10904447)

**Model NURBS geometry, generate structured meshes, and use the same spline basis for analysis.** Build curves, surfaces, and volumes with the Fortran library or work interactively in ForCAD Studio. Studio can export an editable project as a Fortran program that rebuilds its geometry, patch connections, and meshes.

[Documentation](https://gha3mi.github.io/forcad/) · [First Fortran curve](https://gha3mi.github.io/forcad/page/tutorials/first-curve.html) · [First Studio mesh](https://gha3mi.github.io/forcad/page/tutorials/first-mesh.html) · [API reference](https://gha3mi.github.io/forcad/page/reference/api.html)

## Studio examples

Open any example from **Home → Samples** in ForCAD Studio, or select its name below to get the project. Mesh counts run from coarse to fine.

<table>
<tr>
<td width="50%" valign="top">
<a href="examples/studio/chess.fcad"><img src="docs/images/chess.webp" alt="A chessboard with two sets of solid NURBS pieces." width="480" height="300"><br><strong>Chess</strong></a><br>
A board and pieces assembled from NURBS volumes.
</td>
<td width="50%" valign="top">
<a href="examples/studio/head.fcad"><img src="docs/images/head.webp" alt="Two views of a head modeled with freeform patches." width="480" height="300"><br><strong>Head</strong></a><br>
A portrait assembled from freeform surface patches.
</td>
</tr>
<tr>
<td width="50%" valign="top">
<picture>
<source media="(prefers-reduced-motion: no-preference)" srcset="docs/images/plate.gif">
<img src="examples/studio/previews/plate.png" alt="Formed plate with bends, holes and slots" width="480" height="300">
</picture><br>
<a href="examples/studio/plate.fcad"><strong>Plate</strong></a> · <a href="docs/images/plate.gif">Animation</a><br>
Four bends, six holes and three slots in a sheet midsurface. The finest mesh has 9 864 quads.
</td>
<td width="50%" valign="top">
<picture>
<source media="(prefers-reduced-motion: no-preference)" srcset="docs/images/bracket.gif">
<img src="examples/studio/previews/bracket.png" alt="Saddle bracket with three passages" width="480" height="300">
</picture><br>
<a href="examples/studio/bracket.fcad"><strong>Bracket</strong></a> · <a href="docs/images/bracket.gif">Animation</a><br>
A chamfered bore, a freeform opening and an inclined passage share one 31 590-cell hex mesh.
</td>
</tr>
<tr>
<td width="50%" valign="top">
<picture>
<source media="(prefers-reduced-motion: no-preference)" srcset="docs/images/gear.gif">
<img src="examples/studio/previews/gear.png" alt="Hypoid ring gear with spiral teeth" width="480" height="300">
</picture><br>
<a href="examples/studio/gear.fcad"><strong>Gear</strong></a> · <a href="docs/images/gear.gif">Animation</a><br>
A hypoid ring gear with 24 spiral teeth, an 18 mm shaft offset and illustrative tooth flanks.<br>Hexes &nbsp; 2 832 → 22 656 → 76 464
</td>
<td width="50%" valign="top">
<picture>
<source media="(prefers-reduced-motion: no-preference)" srcset="docs/images/pipe.gif">
<img src="examples/studio/previews/pipe.png" alt="Hollow pipe bent in two planes" width="480" height="300">
</picture><br>
<a href="examples/studio/pipe.fcad"><strong>Pipe</strong></a> · <a href="docs/images/pipe.gif">Animation</a><br>
An editable NURBS control lattice bends a pipe in two planes. Its final mesh has 14 400 hexes.
</td>
</tr>
<tr>
<td width="50%" valign="top">
<picture>
<source media="(prefers-reduced-motion: no-preference)" srcset="docs/images/airfoil.gif">
<img src="examples/studio/previews/airfoil.png" alt="Structured grid around a cambered airfoil" width="480" height="300">
</picture><br>
<a href="examples/studio/airfoil.fcad"><strong>Airfoil</strong></a> · <a href="docs/images/airfoil.gif">Animation</a><br>
A structured grid wraps around a cambered airfoil and expands to a rounded outer boundary.<br>Quads &nbsp; 1 498 → 5 992 → 13 482
</td>
<td width="50%" valign="top">
<picture>
<source media="(prefers-reduced-motion: no-preference)" srcset="docs/images/nozzle.gif">
<img src="examples/studio/previews/nozzle.png" alt="Nozzle with three swept guide vanes" width="480" height="300">
</picture><br>
<a href="examples/studio/nozzle.fcad"><strong>Nozzle</strong></a> · <a href="docs/images/nozzle.gif">Animation</a><br>
Three swept guide vanes turn the passage around a shaped centerbody toward a six-lobed outlet.<br>Hexes &nbsp; 3 456 → 27 648 → 93 312
</td>
</tr>
<tr>
<td width="50%" valign="top">
<picture>
<source media="(prefers-reduced-motion: no-preference)" srcset="docs/images/joint.gif">
<img src="examples/studio/previews/joint.png" alt="Three beams joined to a stiffened column" width="480" height="300">
</picture><br>
<a href="examples/studio/joint.fcad"><strong>Joint</strong></a> · <a href="docs/images/joint.gif">Animation</a><br>
Three IPE 300 beams meet an HE 300 B column. The mesh follows the root fillets, flange cutbacks and six end-plate holes.<br>Hexes &nbsp; 3 778 → 7 243 → 19 418
</td>
<td width="50%" valign="top">
<picture>
<source media="(prefers-reduced-motion: no-preference)" srcset="docs/images/frame.gif">
<img src="examples/studio/previews/frame.png" alt="Two-storey structural steel frame" width="480" height="300">
</picture><br>
<a href="examples/studio/frame.fcad"><strong>Frame</strong></a> · <a href="docs/images/frame.gif">Animation</a><br>
Girders, joists and diagonal braces connect nine columns across four bays and two storeys.<br>Hexes &nbsp; 3 597 → 28 776 → 97 119
</td>
</tr>
</table>

## Start ForCAD Studio

Install [Pixi](https://pixi.sh/). On macOS and Windows, complete the [platform setup](https://gha3mi.github.io/forcad/page/reference/build.html#platform-prerequisites).

```sh
git clone https://github.com/gha3mi/forcad.git
cd forcad
git switch --detach v1.2.0
```

From the ForCAD folder, run the launch command for a compiler supported on your platform.

| Compiler | Version | Linux x86-64 | macOS Intel / Apple silicon | Windows x64 | Launch ForCAD Studio |
| --- | --- | :---: | :---: | :---: | --- |
| GNU Fortran | 16.2.0 | ✓ | ✓ | — | `pixi run -e gnu fpm run --profile release` |
| Intel ifx | 2026.2.1 | ✓ | — | ✓ | `pixi run -e intel fpm run --profile release` |
| LLVM Flang | 23.1.6 | ✓ | — | ✓ | `pixi run -e flang fpm run --profile release` |
| NVIDIA HPC SDK (beta) | 26.11ng-beta | ✓ | — | — | `pixi run -e nvhpc fpm run --profile release` |

Pixi sets up the environment on first launch. For NVIDIA, install the HPC SDK first and add its compilers to your `PATH`.

## Use ForCAD in Fortran

To use ForCAD without Qt, add this dependency to your project’s `fpm.toml`.

```toml
[dependencies]
forcad = { git = "https://github.com/gha3mi/forcad.git", tag = "v1.2.0", features = ["core"] }
```

From a checkout, build Core with `pixi run -e gnu fpm build --features core,release`. The handbook lists [build and test commands](https://gha3mi.github.io/forcad/page/reference/build.html#build-and-run) and [benchmarks](https://gha3mi.github.io/forcad/page/reference/examples.html#benchmarks).

This function evaluates a NURBS curve at parameter `u`. Supply a knot vector, one row of coordinates per control point and one weight per row.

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

**Dependencies.** Core uses [forIGES](https://github.com/rweed/forIGES) for IGES exchange and [fordebug](https://github.com/gha3mi/fordebug) for diagnostics. ForCAD Studio also uses OpenMP, Qt 6 and [qt-fortran](https://github.com/jacobwilliams/qt-fortran).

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
| [Build geometry](https://gha3mi.github.io/forcad/page/fortran/index.html) | Define Bézier, B-spline or NURBS patches from controls, primitives or fitted data. Extrude, revolve, sweep, loft or fill boundaries. Fillet or chamfer profile corners. |
| [Link dimensions](https://gha3mi.github.io/forcad/page/how-to/project-parameters.html) | Define parameters and formulas, such as `Height = 2 * Width`. Edit a driving value to update dependent features, patterns and mesh sizes. |
| [Work in local coordinates](https://gha3mi.github.io/forcad/page/how-to/working-frame.html) | Define a frame from a face and an edge or three points. Build on a tilted plane, align parts, snap controls and measure along local axes. |
| [Edit and refine patches](https://gha3mi.github.io/forcad/page/reference/studio-fortran.html) | Drag dimensions and control points or type exact values and weights in the viewport. Edit knots and degree, split a patch or extract a face, section or parameter range. |
| [Transform and deform](https://gha3mi.github.io/forcad/page/how-to/free-form-deformation.html) | Move, rotate, scale or mirror geometry. Repeat patches and assemblies in linear or circular patterns. Bend a patch or a whole assembly with an editable NURBS control lattice. |
| [Connect patches](https://gha3mi.github.io/forcad/page/explanation/multipatch.html) | Join curve ends, surface edges or volume faces. Color joins by continuity, preserve tangency when editing shared controls, propagate splits and extend free faces. |
| [Generate structured meshes](https://gha3mi.github.io/forcad/page/how-to/mesh-a-multipatch.html) | Generate line, quadrilateral and hexahedral cells by count or target size. Match nodes across joined faces, refine or coarsen the mesh and inspect cells on a section plane. |
| [Navigate large models](https://gha3mi.github.io/forcad/page/reference/studio.html#customize-viewport-quality) | Set pixel spacing, curvature tolerance and antialiasing. Enable Auto FPS to adjust detail during navigation. |
| [Light and shade a model](https://gha3mi.github.io/forcad/page/reference/studio.html#adjust-project-lighting) | Map color, roughness and relief. Trace reflections and refraction. Adjust the lens, shadows and exposure. Light the scene with a parametric sky or HDR panorama. |
| [Inspect and measure](https://gha3mi.github.io/forcad/page/reference/studio-fortran.html) | Explore parameter domains and basis plots, probe derivatives, find closest points and measure distance, length, area or volume. |
| [Isogeometric analysis](https://gha3mi.github.io/forcad/page/iga/index.html) | Use basis values, physical gradients and quadrature weights to assemble systems in Fortran with shared degrees of freedom across patches. |
| [Shape sensitivity](https://gha3mi.github.io/forcad/page/fortran/shared-face-volume-sensitivity.html) | Compute how lengths, areas and volumes respond to changes in control positions or weights, including controls shared by adjacent patches. |
| [Save and exchange models](https://gha3mi.github.io/forcad/page/reference/file-formats.html) | Work in FCAD project tabs with Undo and Redo. Exchange IGES curves and surfaces, export VTK geometry or meshes, or rebuild a project from generated Fortran code. |
| [AI Assistant](https://gha3mi.github.io/forcad/page/assistant/index.html) | Ask an agent to build geometry from dimensions or reference images, edit the model, or generate a mesh. Review changes, locate results in the viewport or coordinate a team of agents. |

---

*Co-authored with [OpenAI’s Codex](https://openai.com/codex/) since v1.0.0.*

[Report an issue](https://github.com/gha3mi/forcad/issues) · [Cite ForCAD](https://doi.org/10.5281/zenodo.10904447) · [BSD 3-Clause License](LICENSE)
