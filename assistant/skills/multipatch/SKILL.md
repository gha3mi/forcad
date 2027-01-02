---
name: multipatch
description: Plan oriented endpoint, edge or face joins, distinguish positional and derivative continuity and validate a multipatch.
---

# Connect native patches

## Establish topology

A Studio assembly here is a multipatch of one rank. Preserve gaps or separate moving parts unless the user wants a connection. Endpoint joins connect curves, oriented edges connect surfaces and oriented faces connect volumes. Coincidence alone does not establish a saved join or a mechanical constraint.

Use `inspect_assembly` by ID. Start with validation and counts. Page `members`, `joins` or shared `controls` separately. For example, follow `next_member_offset` as `member_offset` while `members_have_more`. Preserve the A/B order. Check reversals on edges and both tangential axes, swaps and reversals on faces.

## Define the joins

1. For new geometry use `build_model` with an assembly name, retained outputs and intended joins. Member references in this plan are one-based output positions. For existing patches use `assemble` directly with name, kind, member IDs and complete oriented joins when known. A replacement needs the existing ID.
2. Use `preview_interfaces` with an existing ID or kind and members to discover or diagnose interfaces. Supply `expected` for specific expectations while retaining other joins. Use `joins` for a complete replacement. An empty list removes all joins. Supply orientation flags for verification or omit them for discovery.
3. Check positional continuity over the whole boundary. For parametric continuity Cⁿ verify matching derivatives to order n. For geometric Gⁿ with n positive set `geometric: true` and supply the n normal transition derivatives of normalized B with respect to A in `reparameterization`. Continuity −1 records an unconstrained pair. Never weaken a failed requirement to obtain a successful edit.
4. Read `can_apply`, `proposed_join_count` and `apply_issue`. Keep the same `preview_revision` when paging. Commit a reviewed plan through `assemble` with name and ticket. A changed project or superseding preview requires a fresh review.

## Check

Identify intentional exteriors, missing pairs, ambiguous orientation and continuity mismatches separately. Verify actual saved joins, affected members and stale meshes. Use `patch-editing` for connected refinement, `structured-meshing` for shared nodes.

## Example

The two-surface panel in `geometry-construction` should have one shared edge. Use its returned assembly ID.

```json
{"name":"inspect_assembly","arguments":{"id":1,"detail":"joins"}}
```
