---
name: multipatch
description: Design, join, inspect, and refine native assemblies while preserving interface orientation and continuity.
---

# Assemble and validate patches

**New construction.** In one `build_model` request, specify the patch steps, final `outputs` and the `assembly` name. The same command validates the joins and creates the assembly. Use the returned assembly ID directly for mesh sizing.

**Existing geometry**

1. For a rigid move or remesh, use the assembly ID. For an existing assembly, read validation and join counts with `inspect_assembly`. Request `detail: "members"` for patch IDs, `"joins"` for interfaces or `"controls"` for shared controls. Each list has a zero-based offset. For example, while `members_have_more` is true, use `next_member_offset` as `member_offset` and keep the original `design_revision` as `if_revision`.
2. When member IDs and the complete oriented joins are known, call `assemble` directly with them. To discover, verify or review interfaces first, call `preview_interfaces` with the assembly’s `id`, or with `kind` and `members` for a new assembly. Use `expected` to add or update specific joins while retaining the other saved joins. Use `joins` to review a complete replacement, including an empty list to remove every join. Omit orientation flags to discover the mapping, or supply them to verify it. Set `continuity: -1` for an explicitly unconstrained pair, even when its boundaries are apart.
3. Check `can_apply`, `proposed_join_count` and any `apply_issue`. Use the same `preview_revision` with a filter, offset and limit to read another page. An open boundary can be a legitimate exterior. Once reviewed, call `assemble` with the name and revision. It applies the whole reviewed plan in one Undo step.
4. Read validation from the edit result. Inspect the definition if it leaves an interface question open. Report unjoined members or unconstrained interfaces as such. When changing a connected assembly, preview control or refinement adjustments before applying them and verify the affected member IDs afterward. Check the linked mesh state when the edit affects its source.

Discovery checks positional continuity across the whole boundary. For a smooth join, add `continuity` to an expected pair in `preview_interfaces` or `preview_model`. For geometric continuity of order `n > 0`, also set `geometric: true`. Supply the first `n` normal derivatives of patch B’s normalized parameter with respect to patch A’s in `reparameterization`. A `continuity_mismatch` means the boundaries meet but fail the requested smoothness. Review the geometry and transition data before Apply. Preserve the verified join's A/B order and continuity fields. If the project changes or a different interface plan is previewed, request a fresh preview before applying.
