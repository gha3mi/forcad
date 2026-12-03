---
name: multipatch
description: Design, join, inspect, and refine native assemblies while preserving interface orientation and continuity.
---

# Assemble and validate patches

1. Identify member patches of the same dimension and the boundaries intended to meet. For an existing assembly, read its validation and join count with `inspect_assembly`. Request `detail: "members"` for its patch IDs, `"joins"` for the relevant interface page, or `"controls"` for the shared controls involved in a local edit. A rigid move or remesh needs only the assembly ID.
2. Call `preview_interfaces` with the draft’s `kind` and `members`, or with an existing assembly’s `id`. For a known design connection pass an `expected` pair with `patch_a`, `side_a`, `patch_b` and `side_b`. Omit orientation flags to discover the mapping, or include them to check a proposed mapping. Use the returned `join` only for an intended, unambiguous interface. An open edge or face can be a legitimate exterior. Review `filter: "issues"` and page through the relevant results before Apply.
3. Use `assemble` with explicit members and interfaces. Verify the paired boundaries and tangential orientation from the actual geometry. Specify only the continuity the design supports. For a geometric continuity constraint, use the required normal transition derivatives and verify the result in ForCAD Studio.
4. Inspect the updated definition and check reported validation. Report unjoined members or unconstrained interfaces as such. When changing a connected assembly, preview control or refinement adjustments before applying them and verify the affected member IDs afterward. Check the linked mesh state when the edit affects its source.

The preview checks positional continuity across the whole boundary. Preserve existing continuity orders and transition data when editing a saved assembly. Pass the returned `preview_revision` to `assemble`. If Studio reports a stale preview, inspect the changed project and preview again.
