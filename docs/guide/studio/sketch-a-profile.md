title: Create a constrained sketch
category: Create

Create a line whose first endpoint stays fixed and whose second endpoint follows a driving dimension.

1. Choose a [working frame](working-frame.html). The example uses **World**.
2. Save the following object as `track.json`.
3. Choose **Create → From data → Sketch** and open the file.

```json
{
  "name": "Track",
  "vertices": [[0, 0], [4, 2]],
  "constraints": [
    {"kind": "fix", "a": 1},
    {"kind": "horizontal", "a": 1, "b": 2},
    {"kind": "dx", "a": 1, "b": 2, "driver": 1}
  ],
  "dimensions": [{"value": 6}]
}
```

The second vertex starts at (4, 2). The solver moves it to **(6, 0)** in the sketch frame. The first point, horizontal direction and signed X distance together leave zero free degrees of freedom. Open [Parameters](project-parameters.html) and change the driving dimension to 8. The endpoint moves to (8, 0).

Use either XY or XYZ rows throughout a sketch. Vertex and driver numbers start at 1. A driver refers to the corresponding entry in `dimensions`. Use model units for lengths and degrees for angles. Set `"closed": true` to connect the last vertex to the first. A conflicting constraint leaves the project unchanged.

## Reuse a segment

Select **Track** in Scene. Save the following object in a second file and open it with **Create → From data → Segment**.

```json
{"name": "Rail", "segment": 1}
```

**Rail** follows the first segment in vertex order. Edit the driver again to check that both curves update together. Each creation or accepted dimension edit has its own **Undo**.

**Fortran.** Use `project%sketch` with local vertex rows and an array of `sketch_constraint` from `forcad_core`. Read the solved points, remaining degrees of freedom and redundant constraint indices with `project%sketch_data`. Use `project%sketch_edge` to link a segment.

**Assistant.** The corresponding commands are `design.sketch` and `design.sketch-edge`. Read the current `design_revision` with `design.inspect` before each edit. Supply the frame name for a local sketch. The Assistant defaults to World.
