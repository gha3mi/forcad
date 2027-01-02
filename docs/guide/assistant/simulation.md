title: Check regions and solver results
category: Design

Enable **Studio tools** and select a current mesh or spline in **Scene**. Use its one-based IDs. Recheck the target and its numbering after edits or remeshing.

## Verify a region

> Create a node set named Supports with IDs 1, 2 and 3. Read back the members and leave all coordinates unchanged.

`edit_set` writes a whole set. `inspect_sets` can read it back in pages. Check all members before replacing a region. For side pairs, coefficients and elements see [Named sets](../studio/named-sets.html).

## Check a connected solver

> Check which solver target is connected. If permitted, run it once and report the status. Leave the project results unchanged until I ask you to accept them.

`inspect_simulation` reports the target, policy and state. Only the [host application](../api/document.html#register-a-simulation) can connect a solver. A saved project cannot grant control. For `set_simulation`, the host must enable `allow_assistant` and Studio approvals still apply. Each request needs the current generation and design revision.

A request may still be waiting for inputs. Inspect again before reporting completion. **Current** can appear before or after acceptance. Look for `available=true` before asking to [accept a result](../studio/simulation.html#keep-a-result). Acceptance stores the run as one undoable edit.

## Read a field

> List the fields and units on this mesh. If it has a nodal temperature field, show its range using viridis and report the temperature at node 3.

`inspect_fields` lists stored fields and recorded times. `set_field_view` controls [Display fields](../studio/display-fields.html). `probe_field` reads an entity by ID and can include set membership. A coefficient probe returns the stored coefficient. The viewport samples the spline field on the existing mesh.

> Pause playback at the middle recorded step and report the displacement history at the tip, with units and times.

For [playback](../studio/playback.html), `set_field_view` uses `action="playback"`. `probe_field` returns histories in pages. Check which steps the answer covers. For live samples use **Follow** to hold or resume the view.
