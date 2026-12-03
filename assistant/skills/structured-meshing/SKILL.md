---
name: structured-meshing
description: Generate or replace structured meshes using native patch counts or physical target size, and verify conforming volume meshes.
---

# Size and verify a structured mesh

1. Resolve the patch, assembly, or existing mesh ID. Use the assembly summary to check its rank and validation. For a new assembly or an interface diagnostic, use `preview_interfaces` to check the intended joins and orientation before meshing. For a conforming hex mesh, verify that the source is a volume assembly whose interfaces can share nodes.
2. Preview the intended mesh with `preview_mesh`. Choose exactly one sizing method: `cells` in U/V/W order, `patch_cells` keyed by member ID, or `target_size` in model units. Set `conforming:true` for a stitched volume assembly. Exact counts stay fixed by default. Target-size estimates synchronize by default. Set `synchronize:true` to propagate compatible counts across connected directions.
3. Review `total_cells`, `can_apply` and the interface conflicts. Each conflict identifies both patch IDs, sides, mapped axes, requested counts and the synchronized count. `cells` gives the counts that Apply will use. For large assemblies start with `detail:"changes"` and page with `next_offset` if needed. If a conforming mesh is blocked, preview synchronized sizing or correct the specified counts.
4. Send the reviewed target, sizing, options and `preview_revision` to `mesh`. Omit report options such as `detail` and `offset`. If the preview is stale, preview again before requesting approval. One Apply creates or replaces the mesh in one Undo step. Inspect the result before reporting a conforming mesh.
