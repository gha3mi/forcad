title: Check FEM and IGA results

Start from the checkout root. Choose the smallest example that exercises your workflow.

| Goal | Program | Check |
| --- | --- | --- |
| Drive a callback without Qt | [Core rod](../core/simulation.html#check-the-connection) | 350 K at the midpoint |
| Plot a scalar without Qt | [Render plate](../render/field-visualization.html) | 400 K center and 300 K edges |
| Inspect a region in Studio | [Extruded plate](../studio/display-fields.html) | 32 hexes, 90 nodes and a 10 K temperature difference |
| Change a design variable and solve again | [Studio cantilever](../studio/simulation.html) | 41 samples and a final tip displacement of −0.8 mm |

Run the beam on the desktop to explore the connected solver. For an unattended check, set `QT_QPA_PLATFORM=offscreen` in the environment. The program then doubles the height from 10 to 20 mm, rebuilds the mesh and checks a new 41-sample response. The tip displacement changes from −0.8 to −0.1 mm.

```sh
pixi run -e gnu fpm run --features example-studio,release --example example-simulation
```

## Try a larger project

Choose any program below. Each writes an editable project and a matching PNG to `build/`. Move existing outputs before repeating a run. Set `QT_QPA_PLATFORM=offscreen` for a capture without a desktop window.

```sh
pixi run -e gnu fpm run --features example-studio,release --example example-pressure-cylinder
pixi run -e gnu fpm run --features example-studio,release --example example-barrel-vault
pixi run -e gnu fpm run --features example-studio,release --example example-thermal-stack
pixi run -e gnu fpm run --features example-studio,release --example example-aerodynamic-floor
```

On the desktop, the cylinder, vault and thermal examples start [playback](../studio/playback.html) of their recorded fields. The floor example connects a [live producer](../api/document.html#follow-a-live-producer) after saving the initial field. The producer runs only while the host is active. The offscreen check requests two updates directly.

Open the saved project, switch **Geometry** off and **Meshes** on, then select the owner listed below. Use **Mesh → Display fields** to reproduce the capture. The deformation scale changes only the display.

### Pressure cylinder

Select the **Pressure cylinder** mesh in `pressure-cylinder.fcad`. Choose **Hoop stress**, the plasma palette and **Displacement** at 400×. The [cylinder example](https://github.com/gha3mi/forcad/blob/main/examples/studio/example_pressure_cylinder.f90) samples the Lamé solution for a closed-end cylinder with 16 MPa internal pressure and zero external pressure. The hoop stress drops from 34 MPa at the 30 mm bore radius to 18 MPa at the 50 mm outer radius.

![Hoop stress decreases from 34 MPa at the yellow inner wall to 18 MPa at the purple outer wall](../../media/studio/pressure-cylinder.png)

Change `pressure` to 8 MPa to halve both stress values. The two half cylinders share both seams. Inspect the 1,024 oriented sides in **Bore**, or switch to **von Mises** to see a single value at the center of each of the 8,192 hexes.

### Barrel vault

Select the **Barrel vault** multipatch in `barrel-vault.fcad`. Choose component 3 of **Deflection**, the viridis palette and **Deflection** at 12×. The [vault example](https://github.com/gha3mi/forcad/blob/main/examples/studio/example_barrel_vault.f90) prescribes a displacement that vanishes at both eaves and both ends. Two rational panels share three coefficients along the crown, giving 15 unique coefficients.

![The purple center of the curved roof deflects by 25 mm while the yellow edges remain fixed](../../media/studio/barrel-vault.png)

The middle crown coefficient is −50 mm. The quadratic basis has weight 0.5 there at midspan, so the displayed displacement reaches −25 mm. Compare the coefficient probe with a viewport probe at the crown. Halve `peak` to halve both values.

### Formula underfloor

Select the **Twin tunnel floor** mesh in `aerodynamic-floor.fcad` and choose **Pressure coefficient** with the viridis palette. The [floor example](https://github.com/gha3mi/forcad/blob/main/examples/studio/example_aerodynamic_floor.f90) reads the existing mesh through `visit_mesh` and supplies an illustrative dimensionless field without running a flow solver. Both tunnels show a pressure minimum. At time zero the **Strong suction** set contains the 328 hexes whose eight nodal values average below −1.

![Two regions of low pressure on the existing mesh of the Formula floor](../../media/studio/aerodynamic-floor.png)

Replace the prescribed distribution in `pressure_at` with a call to your own solver. Keep the node order and return the source revision with the results. The bundled Formula project stays unchanged.

### Thermal stack

Select the **Thermal stack** volume in `thermal-stack.fcad`. Choose **Z gradient** with the plasma palette. The [stack example](https://github.com/gha3mi/forcad/blob/main/examples/studio/example_thermal_stack.f90) uses one spline element per layer. The two thin insulating layers have the steepest gradient at −10 K/mm. Switch to **Temperature** to see a continuous profile through the interfaces, from 364 K to 300 K.

![Two thin blue layers have a temperature gradient of minus 10 K per millimetre](../../media/studio/thermal-stack.png)

The reference profile uses steady one-dimensional conduction with perfectly bonded layers and insulated sides. The program evaluates the temperature directly on the spline at the midplane and checks for 332 K. Change the sample times in `seconds` to adjust the timing of the load cycle. The five element values and 24 temperature coefficients share one display mesh of 3,240 hexes.
