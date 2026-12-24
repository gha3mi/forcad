title: Review assembly joins before applying them

Select the patches or name an existing assembly. Enable **Studio tools** in the Assistant. For a new assembly made from existing patches, choose members of the same dimension.

> Preview the joins on this assembly. Show the proposed join count, any missing or ambiguous matches, and the face orientation. Wait for me to review them.

1. State which boundaries must meet. ForCAD checks curve endpoints, surface edges or volume faces. It can discover coincident boundaries. To detect a gap between two specific faces, identify them as an expected pair.
2. Review the report. An **open** boundary may be an intended exterior. A **missing** join means the requested boundaries fail to meet. If several patches share a boundary, name the two sides you want to join. If those two sides match in more than one orientation, specify the edge direction or face mapping as well. The report can still show **ambiguous** alternatives. Only pairs marked as proposed are included when you apply the plan. If you request smoothness, a **continuity mismatch** means the boundaries meet but fail that derivative check. An explicitly **unconstrained** pair has continuity order `-1` and may be apart.
3. For an existing assembly, say whether you want to add or change a particular join, or replace the entire list. Check the proposed join count. Filtering the report or asking for the next page leaves the complete plan intact.
4. Ask the Assistant to apply the reviewed joins. If the project changes or you preview a different interface plan, request a fresh preview. One **Undo** restores the previous assembly definition.

For joins on geometry that has yet to be built, use the [construction preview](review-edits.html). For the underlying boundary and continuity conventions, see [Multipatch interfaces](../explanation/multipatch.html).
