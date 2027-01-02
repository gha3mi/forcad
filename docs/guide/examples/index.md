title: Examples
ordered_subpage: simulation.md

Choose a Studio project for an interactive edit or a Fortran program to reproduce a result from source.

## Studio projects

Open **Home → Samples** and select a project. Studio opens an editable copy. Choose **Model → Parameters** and try one edit from the table. Use **Undo** to restore the previous value or **Project → Save as** to keep your changes.

<div class="sample-grid">
  <a href="../../media/studio/chess.png"><img src="../../media/studio/chess.png" width="800" height="500" alt="Chessboard with turned pieces and a wooden border">Chess</a>
  <a href="../../media/studio/robot.png"><img src="../../media/studio/robot.png" width="800" height="500" alt="Five-axis robot and gripper">Robotic Arm</a>
  <a href="../../media/studio/formula.png"><img src="../../media/studio/formula.png" width="800" height="500" alt="Single-seater with front and rear wings">Formula 1 Car</a>
  <a href="../../media/studio/villa.png"><img src="../../media/studio/villa.png" width="800" height="500" alt="Villa with adjustable sun screens">Modern Villa</a>
  <a href="../../media/studio/guitar.png"><img src="../../media/studio/guitar.png" width="800" height="500" alt="Electric guitar with strings and pickups">Electric Guitar</a>
  <a href="../../media/studio/station.png"><img src="../../media/studio/station.png" width="800" height="500" alt="Orbital modules with paired solar arrays">Space Station</a>
</div>

| Project and Fortran source | Edit | What to check |
| --- | --- | --- |
| [Chess](../getting-started/explore-studio.html) · [`example-chess`](https://github.com/gha3mi/forcad/blob/main/examples/studio/example_chess.f90) | Change `RookHeight` from 55 to 62 mm. | All four rooks grow. The board and the other piece families keep their dimensions. |
| Robotic Arm · [`example-robot`](https://github.com/gha3mi/forcad/blob/main/examples/studio/example_robot.f90) | Change `Shoulder` from 114° to 99°, then set `JawGap` to 31 mm. | The wrist follows the arm. The two gripper pads approach one another. |
| Formula 1 Car · [`example-formula`](https://github.com/gha3mi/forcad/blob/main/examples/studio/example_formula.f90) | Reduce `RearFlap` from 27° to 11°. | The rear flap, lip and trailing tab rotate together. Inspect the gap above the main plane. |
| Modern Villa · [`example-villa`](https://github.com/gha3mi/forcad/blob/main/examples/studio/example_villa.f90) | Change `ScreenAngle` from 32° to 65°. | The sun screens rotate. Enable **Render** to see interior lighting. |
| Electric Guitar · [`example-guitar`](https://github.com/gha3mi/forcad/blob/main/examples/studio/example_guitar.f90) | Increase `BodyWidth` from 340 to 360 mm. | Both wings widen around the center block. The scale length stays at 640 mm. |
| Space Station · [`example-station`](https://github.com/gha3mi/forcad/blob/main/examples/studio/example_station.f90) | Set `ArrayTilt` to 35° from the original 22°. | The solar wings rotate in pairs. The radiator banks stay fixed. |

Use **Meshes** to see the grids and **Render** to see materials and lighting. After editing geometry, use [Mesh → Update stale](../studio/mesh-a-volume.html#update-meshes-after-geometry-edits) when the affected mesh needs rebuilding.

To regenerate any one of these editable projects, follow the [Studio program instructions](#studio-programs). Each generator writes a fresh copy under `build/`, reopens it and checks the saved meshes. The [Studio command line](../studio/cli.html) also opens bundled projects. For example, open the arm with `--sample robot`. To inspect it with the [Assistant](../assistant/review-edits.html), ask “Which parameter controls the jaw opening?” and review the target before approving edits.

These are design studies. The generators check cell quality on selected assemblies. The linked motions describe geometry. Verify mechanical clearance, loads and mesh convergence separately for your application.

## Fortran examples

Start with a result you want to reproduce. Each program runs independently from the checkout root. Open its source, change a dimension or setting and rerun the same command. Choose a [compiler environment](../getting-started/build.html#supported-compilers) and replace the name after `--example` with a target from the same section.

- [Core](#core-programs) constructs, edits and measures geometry, connects patches and transfers simulation data.
- [Render](#render-programs) traces images and queries geometry on the CPU without Qt.
- [Studio](#studio-programs) creates editable projects and displays fields in Qt.

Results go to `build/`. Move earlier outputs before repeating a run. The CSV data and bundled projects used as inputs ship with the checkout.

### Core programs

```sh
pixi run -e gnu fpm run --features example-core,release --example example-curve
```

#### Geometry and design

| Program and source | Task and guide | Check with the supplied parameters |
| --- | --- | --- |
| [`example-curve`](https://github.com/gha3mi/forcad/blob/main/examples/core/example_curve.f90) | [Read back a rational arc from IGES](../getting-started/run-curve-example.html) | The midpoint is 2 in from the origin. Change `radius` and compare the two VTK files. |
| [`example-surface`](https://github.com/gha3mi/forcad/blob/main/examples/core/example_surface.f90) | [Refine a canopy and undo the refinement](../core/refine-a-patch.html) | Three probes stay fixed as the control net goes from 3 × 2 to 5 × 3 and back. |
| [`example-volume`](https://github.com/gha3mi/forcad/blob/main/examples/core/example_volume.f90) | [Slice a transformed support](../core/slice-a-volume.html) | The area at `cut = 0.5` is 4.5 m². Move the cut toward the smaller end. |
| [`example-periodic-curve`](https://github.com/gha3mi/forcad/blob/main/examples/core/example_periodic_curve.f90) | [Adjust the lift of a periodic cam](../core/periodic-curve.html) | Eight independent controls give matching positions and tangents across the seam. |
| [`example-working-frame`](https://github.com/gha3mi/forcad/blob/main/examples/core/example_working_frame.f90) | [Rotate a clamp in a tilted fixture](../core/transform-a-patch.html) | An 8 mm depth has world components (0, −4.8, 6.4) mm. The spindle lifts the clamp 5 mm. |
| [`example-constrained-profile`](https://github.com/gha3mi/forcad/blob/main/examples/core/example_constrained_profile.f90) | [Round or bevel a bracket](../core/round-a-profile-corner.html) | The sketch has no free parameters. With a 5 mm setback the lengths are 62.854 and 62.071 mm. |
| [`example-loft-extrude`](https://github.com/gha3mi/forcad/blob/main/examples/core/example_loft_extrude.f90) | [Loft a plate with an elliptical opening](../core/loft-sections.html) | Compare the full 36.256 mm³ plate with its half and quarter models. |
| [`example-revolve`](https://github.com/gha3mi/forcad/blob/main/examples/core/example_revolve.f90) | [Bend an annulus around a tilted axis](../core/revolve-a-profile.html) | A 90° elbow contains 240,571.607 mm³ of material. Halve the angle to halve the volume. |
| [`example-sweep`](https://github.com/gha3mi/forcad/blob/main/examples/core/example_sweep.f90) | [Sweep a helical pipe with minimum twist](../core/sweep-a-profile.html) | Three turns at a pitch of 1.5 m give a 4.5 m rise. |
| [`example-boundary-fill`](https://github.com/gha3mi/forcad/blob/main/examples/core/example_boundary_fill.f90) | [Close a crowned block from six faces](../core/fill-from-boundaries.html) | Four edges define the cap. A 9 mm rise gives a volume of 46,800 mm³. |
| [`example-deformation`](https://github.com/gha3mi/forcad/blob/main/examples/core/example_deformation.f90) | [Edit a lattice in local coordinates](../core/free-form-deformation.html) | The free end twists by 45° and extends by 5 mm. The root stays fixed. |
| [`example-parametric-design`](https://github.com/gha3mi/forcad/blob/main/examples/core/example_parametric_design.f90) | [Sweep a linked dimension](../core/study-design.html) | At 20 mm width the plate volume changes by 400 mm³ per mm. |

#### Fitting and inspection

| Program and source | Task and guide | Check with the supplied parameters |
| --- | --- | --- |
| [`example-fit-curve`](https://github.com/gha3mi/forcad/blob/main/examples/core/example_fit_curve.f90) | [Fit an airfoil to a simulated scan](../core/fit-a-curve.html) | The maximum residual is about 0.039 mm. Change `uncertainty` and inspect the nose. |
| [`example-fit-surface`](https://github.com/gha3mi/forcad/blob/main/examples/core/example_fit_surface.f90) | [Recover the rise of a bowed panel](../core/fit-a-surface.html) | The fitted center is within 0.05 mm of 18 mm. The VTK scalar shows each survey residual. |
| [`example-fit-volume`](https://github.com/gha3mi/forcad/blob/main/examples/core/example_fit_volume.f90) | [Fit a quarter annulus](../core/fit-a-volume.html) | Compare the two volume errors and check orientation at the quadrature points. |
| [`example-measure`](https://github.com/gha3mi/forcad/blob/main/examples/core/example_measure.f90) | [Measure a tube and its longitudinal half](../core/measure-a-patch.html) | The rim length, base area and material volume all halve. |
| [`example-closest-point`](https://github.com/gha3mi/forcad/blob/main/examples/core/example_closest_point.f90) | [Compare vertex, face and edge clearance](../core/project-a-point.html) | The gaps are 1.500, 1.000 and 1.118 mm. An [interior point](../core/locate-a-point-in-a-volume.html) has zero gap. |

#### Meshes and analysis

| Program and source | Task and guide | Check with the supplied parameters |
| --- | --- | --- |
| [`example-multipatch-surface`](https://github.com/gha3mi/forcad/blob/main/examples/core/example_multipatch_surface.f90) | [Connect roof panels along the crown](../core/sample-a-multipatch.html) | The two grids share 21 nodes. Inspect 480 quads on 525 nodes. |
| [`example-multipatch-volume`](https://github.com/gha3mi/forcad/blob/main/examples/core/example_multipatch_volume.f90) | [Close two pipe seams](../core/sample-a-multipatch.html#check-cell-counts-before-sampling) | The pipe has 5,040 nodes and 3,840 hexes. Every cell passes the orientation check. |
| [`example-mesh-mapping`](https://github.com/gha3mi/forcad/blob/main/examples/core/example_mesh_mapping.f90) | [Map an existing hex mesh](../core/map-mesh-nodes.html) | The bundled CSVs define 23,200 nodes and 20,577 hexes. The first center is at 300.26 K. |
| [`example-solver-interface`](https://github.com/gha3mi/forcad/blob/main/examples/core/example_solver_interface.f90) | [Connect a host calculation](../core/simulation.html) | Between 300 and 400 K, the midpoint stays at 350 K after disconnection. |
| [`example-poisson-surface`](https://github.com/gha3mi/forcad/blob/main/examples/core/example_poisson_surface.f90) | [Integrate a sinusoidal load on a square](../core/run-surface-poisson.html) | 225 free coefficients give an L² error of about 2.67 × 10⁻¹¹. |
| [`example-poisson-volume`](https://github.com/gha3mi/forcad/blob/main/examples/core/example_poisson_volume.f90) | [Integrate the corresponding cube](../core/run-volume-poisson.html) | 216 free coefficients give an L² error of about 2.49 × 10⁻⁶. |

The rod uses analytical callbacks. The two Poisson programs assemble and solve their own example equations. Core supplies geometry, basis functions, quadrature and field data. See [FEM and IGA results](simulation.html) for comparisons across layers.

### Render programs

```sh
pixi run -e gnu fpm run --features example-render,release --example example-direct-nurbs
```

Each guide shows the image generated by its program and a setting to change.

| Program and source | Task and guide | Check with the supplied parameters |
| --- | --- | --- |
| [`example-render`](https://github.com/gha3mi/forcad/blob/main/examples/render/example_render.f90) | [Pick a warped quadrilateral](../render/camera.html#pick-a-native-cell) | Cell 1 at UV (0.5, 0.5). Compare `quad.png` with the linear HDR export. |
| [`example-direct-nurbs`](https://github.com/gha3mi/forcad/blob/main/examples/render/example_direct_nurbs.f90) | [Intersect the original barrel roof](../render/camera.html#direct-cad-in-a-render-scene) | Two rays hit the circular section at heights of 0.70711 and 0.14107 m. |
| [`example-material`](https://github.com/gha3mi/forcad/blob/main/examples/render/example_material.f90) | [Compare three finishes](../render/materials.html#compare-three-finishes) | The stripe shows through the right sphere. |
| [`example-texture`](https://github.com/gha3mi/forcad/blob/main/examples/render/example_texture.f90) | [Map a generated tile](../render/textures.html#compare-uv-and-planar-mapping) | UV and planar coordinates orient the same tile differently. |
| [`example-lighting`](https://github.com/gha3mi/forcad/blob/main/examples/render/example_lighting.f90) | [Illuminate a torus](../render/index.html#render-a-first-scene) | Inspect the disk light, sky, floor shadow and reflection at −1 stop. |
| [`example-progressive`](https://github.com/gha3mi/forcad/blob/main/examples/render/example_progressive.f90) | [Cancel and restart a render](../render/output.html#trace-a-still-image) | After a camera rotation, eight updates complete the new image. |
| [`example-field-render`](https://github.com/gha3mi/forcad/blob/main/examples/render/example_field_render.f90) | [Plot a nodal temperature](../render/field-visualization.html) | The center is 400 K and all four edges are 300 K. |

### Studio programs

```sh
pixi run -e gnu fpm run --features example-studio,release --example example-document
pixi run -e gnu fpm run --features example-studio,release --example example-robot
```

Use the second command with any generator from [Studio projects](#studio-projects). The generators write to `build/` and leave the bundled Home files unchanged. To run the windowed examples without a desktop, set `QT_QPA_PLATFORM=offscreen` before launch. The examples then perform their checks and exit.

| Program and source | Task and guide | Check with the supplied parameters |
| --- | --- | --- |
| [`example-document`](https://github.com/gha3mi/forcad/blob/main/examples/studio/example_document.f90) | [Save and reopen a meshed plate](../api/document.html#create-and-save-a-plate) | The 32 hexes share 90 nodes. Compare `document.fcad` and the exported `document.f90`. |
| [`example-application`](https://github.com/gha3mi/forcad/blob/main/examples/studio/example_application.f90) | [Fit the robot and its mesh](../api/document.html#work-in-a-qt-window) | The native viewport writes `application.png`. |
| [`forcad_logo`](https://github.com/gha3mi/forcad/blob/main/examples/studio/forcad_logo.f90) | [Render the 3D lettering on a transparent background](../render/output.html#transparent-png) | Open `ForCAD-horizontal.fcad` or `ForCAD-vertical.fcad`. Change `Height`, `Depth` or `Gap`. Hide the C control net or change `MeshPitch` and update the A mesh. |
| [`example-parametric-project`](https://github.com/gha3mi/forcad/blob/main/examples/studio/example_parametric_project.f90) | [Change a flange thickness](../api/document.html#edit-a-parameter) | Eight washers follow the seat through 12 → 16 → 12 → 16 mm on edit, Undo and Redo. |
| [`example-simulation`](https://github.com/gha3mi/forcad/blob/main/examples/studio/example_simulation.f90) | [Drive a cantilever from the host](../studio/simulation.html) | Doubling the height reduces tip displacement from 0.8 to 0.1 mm. |
| [`example-pressure-cylinder`](https://github.com/gha3mi/forcad/blob/main/examples/studio/example_pressure_cylinder.f90) | [Inspect cyclic hoop stress](../examples/simulation.html#pressure-cylinder) | Compare 34 MPa at the bore with 18 MPa at the outside wall. |
| [`example-barrel-vault`](https://github.com/gha3mi/forcad/blob/main/examples/studio/example_barrel_vault.f90) | [Play a vibrating spline roof](../examples/simulation.html#barrel-vault) | A −50 mm coefficient produces −25 mm of crown displacement. |
| [`example-thermal-stack`](https://github.com/gha3mi/forcad/blob/main/examples/studio/example_thermal_stack.f90) | [Inspect a layered conductor](../examples/simulation.html#thermal-stack) | The center reaches 332 K. The temperature stays continuous across changes of gradient. |
| [`example-aerodynamic-floor`](https://github.com/gha3mi/forcad/blob/main/examples/studio/example_aerodynamic_floor.f90) | [Stream pressure over the Formula floor](../examples/simulation.html#formula-underfloor) | The first pressure sample identifies 328 strong-suction cells. |
