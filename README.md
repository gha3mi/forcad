<h1><img src="logo/ForCAD-horizontal.png" alt="ForCAD" width="480"></h1>

[![Build and tests](https://github.com/gha3mi/forcad/actions/workflows/CI-CD.yml/badge.svg)](https://github.com/gha3mi/forcad/actions/workflows/CI-CD.yml)
[![Documentation](https://img.shields.io/badge/docs-FORD-336d91)](https://gha3mi.github.io/forcad/)
[![License](https://img.shields.io/badge/license-BSD--3--Clause-blue)](LICENSE)
[![DOI](https://zenodo.org/badge/778032800.svg)](https://doi.org/10.5281/zenodo.10904447)

**ForCAD** is a Fortran toolkit for parametric NURBS modeling, conforming meshes and CPU rendering. Work interactively in Studio or use the same geometry and rendering objects in your own programs.

[Handbook](https://gha3mi.github.io/forcad/) · [Examples](docs/guide/examples/index.md) · [API](docs/guide/api/index.md) · [Benchmarks](docs/guide/benchmarks/index.md) · [Changes](CHANGELOG.md)

## Try Studio

Install [Pixi](https://pixi.sh/) and check the [platform prerequisites](docs/guide/getting-started/build.md#platform-prerequisites). From this checkout, launch Studio with GNU Fortran on Linux or macOS. On Windows, replace `gnu` with `intel` or `flang`.

```sh
pixi run -e gnu fpm run --profile release
```

Open **Home → Samples → Chess**. In **Model → Parameters**, change `RookHeight` from 55 to 62 mm. All four rooks change together. Use **Undo** to restore the original height.

<table>
<tr>
<td><a href="examples/studio/chess.fcad"><img src="examples/studio/previews/chess.png" alt="Chessboard and two sets of pieces" width="300"><br>Chess</a></td>
<td><a href="examples/studio/robot.fcad"><img src="examples/studio/previews/robot.png" alt="Five-axis arm with a parallel gripper" width="300"><br>Robotic Arm</a></td>
<td><a href="examples/studio/formula.fcad"><img src="examples/studio/previews/formula.png" alt="Open-wheel car with front and rear wings" width="300"><br>Formula 1 Car</a></td>
</tr>
<tr>
<td><a href="examples/studio/villa.fcad"><img src="examples/studio/previews/villa.png" alt="Two-storey house with a pool" width="300"><br>Modern Villa</a></td>
<td><a href="examples/studio/guitar.fcad"><img src="examples/studio/previews/guitar.png" alt="Solid-body guitar with six strings" width="300"><br>Electric Guitar</a></td>
<td><a href="examples/studio/station.fcad"><img src="examples/studio/previews/station.png" alt="Orbital laboratory with eight solar wings" width="300"><br>Space Station</a></td>
</tr>
</table>

## Use ForCAD from Fortran

| Module | Purpose | First program |
| --- | --- | --- |
| `forcad_core` | Construct curves, surfaces and volumes. Join patches, mesh them and evaluate FEM and IGA fields. | [Exact quarter circle](examples/core/example_curve.f90) |
| `forcad_render` | Set up a camera, pick a native cell and render a CPU image without Qt. | [Warped quad](examples/render/example_render.f90) |
| `forcad_studio` | Edit projects, name mesh regions and display solver results in Qt. | [Meshed plate](examples/studio/example_document.f90) |

Choose a [standalone example](docs/guide/examples/index.md#fortran-examples) and run it from the checkout root. Each of these programs writes its results to `build/`.

```sh
pixi run -e gnu fpm run --features example-core,release --example example-curve
pixi run -e gnu fpm run --features example-render,release --example example-render
pixi run -e gnu fpm run --features example-studio,release --example example-document
```

The [FEM and IGA examples](docs/guide/examples/simulation.md) use existing meshes and splines. Connect a rod calculation with `example-solver-interface`, plot a temperature field with `example-field-render` or change the height of a cantilever in `example-simulation`. The host program supplies the physics.

For a separate fpm project, follow the [library setup](docs/guide/getting-started/build-library.md). Use the documentation from the same revision as the library.

Core uses [forIGES](https://github.com/rweed/forIGES) and [fordebug](https://github.com/gha3mi/fordebug). Render adds OpenMP and [ForColormap](https://github.com/vmagnin/forcolormap). Studio adds Qt 6 and [qt-fortran](https://github.com/jacobwilliams/qt-fortran).

---

*Co-authored with [OpenAI’s Codex](https://openai.com/codex/) since v1.0.0.*

[Contribute](CONTRIBUTING.md) · [Report an issue](https://github.com/gha3mi/forcad/issues) · [Cite ForCAD](https://doi.org/10.5281/zenodo.10904447) · [BSD 3-Clause License](LICENSE)
