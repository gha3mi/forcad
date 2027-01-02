title: Run a connected solver
category: Meshes

The **Mesh → Simulation** group appears when a host application has connected a solver. Try the cantilever example from the checkout root.

```sh
pixi run -e gnu fpm run --features example-studio,release --example example-simulation
```

A 100 N downward tip load ramps up over one second. The host supplies 41 samples from the Euler–Bernoulli beam equation on the existing hex mesh. For a 200 × 20 × 10 mm beam with Young’s modulus 200 GPa, the tip drops 0.8 mm. The view exaggerates displacement by 20. This example assumes a rectangular beam aligned with X for span, Y for width and Z for height. You can also [verify it without opening a window](../examples/simulation.html).

## Keep a result

1. Wait for **Current** and choose **Accept**. This stores the completed recording in one undoable edit. **Current** describes the inputs used by the run. After acceptance the status stays **Current** and **Accept** becomes unavailable.
2. [Play the recording](playback.html) or [save the project](save-project.html) to keep the fields and samples. An unaccepted calculation stays outside the saved project.
3. Edit **Height** under **Model → Parameters**. Double it to 20 mm. Update the mesh and choose **Run**. With the same load, the tip displacement should drop to 0.1 mm.

## Decide when to update

The mesh and solver each have an update policy. If the mesh is stale and its policy is manual, choose **Mesh → Update stale**. For the solver, **Manual** waits for **Run**, **Automatic** follows input changes and **Deferred** waits for editing to pause. **Stop** cancels a pending or running solve.

| What changed | What to check |
| --- | --- |
| FEM source geometry or mesh | Wait for a current mesh. Recheck IDs and restore any required sets before solving again. |
| IGA spline or declared input | Recompute with the current coefficients, knot spans and sets. |
| Only the IGA display mesh | Studio resamples the spline result. A new solve is needed only if the host also declared this mesh as an input. |
| Camera, colors or displacement scale | Only the display changes. |
| A load outside the project | The host must [invalidate the run](../api/document.html#register-a-simulation). |

**Waiting** means a request is queued. **Outdated** means an input changed. For **Needs input**, check that all required sources and sets still exist. For **Failed**, review the diagnostic before retrying.

Opening a saved project never installs solver callbacks. The [host application](../api/document.html#register-a-simulation) decides whether to permit [Assistant control](../assistant/simulation.html).
