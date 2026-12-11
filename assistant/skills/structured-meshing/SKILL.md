---
name: structured-meshing
description: Generate or replace structured meshes using native patch counts or physical target size, and verify conforming volume meshes.
---

# Size and verify a structured mesh

1. Use the patch, assembly or mesh ID already known from the conversation. If the target is unknown, locate it with one scoped inspection.
2. With a known target and sizing, call `mesh` directly. Choose `cells` in U/V/W order, `patch_cells` keyed by member ID, or `target_size` in project units. For stitched volume assemblies set `conforming:true`. A successful call reports the mesh ID, node and element counts, validity and conforming status. Report the requested result from this response. Remeshing replaces the old mesh in one Undo step.
3. Use `preview_mesh` for a requested estimate or when sizing needs a decision. The preview identifies conflicting member axes, proposed synchronized counts and the total cells. Exact counts stay fixed by default. Target-size estimates synchronize by default. Wait for the preview result before calling `mesh` in a separate tool call. Copy its exact `preview_revision` and repeat the target and sizing. If ForCAD reports an interface problem, inspect the identified boundaries.
4. Use `inspect_mesh_quality` when the user asks about cell distortion or inversion, or a specific diagnostic calls for it. Inspect the affected mesh or cell range. For a requested whole-mesh assessment, continue to `next_offset` until complete. Each finding identifies the patch and exact cell for `pick_mesh_cell`. The measures sample corners and centre. A narrow, intentionally anisotropic cell can fall below the edge-ratio threshold.
5. To inspect a volume mesh, use `set_mesh_view`. U/V/W layers follow patch topology. For a physical cut, choose a working-frame X/Y/Z axis, `grid`, a selected planar `face`, or a `section_plane` with a point and normal. The point can use a named frame and unit. Set either `section_percent` or a signed `section_offset` in model units. Change just `keep_side` to flip the same cut. Read the resolved World point and normal in the camera result. Clear with `{"section_axis":"off"}`.
