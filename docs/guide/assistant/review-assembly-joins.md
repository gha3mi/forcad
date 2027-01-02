title: Check joins before creating a multipatch
category: Design

Select curve, surface or volume patches of one kind in **Scene**, or name an existing multipatch. With **Studio tools** enabled, ask for a report before editing.

> Preview the joins on this assembly. Show the proposed join count, any missing or ambiguous matches and each boundary orientation. Wait for me to review them.

Identify any pair that must meet, even if a gap is suspected. Automatic discovery can find coincident boundaries. Specifying an expected pair lets Studio report a missing join.

## Read the report

| Finding | What to check |
| --- | --- |
| Proposed | Confirm the two members, boundaries, direction and continuity. Only proposed pairs enter the plan. |
| Open | An exterior boundary can be intentional. Check whether a neighbor is expected. |
| Missing | The requested boundaries fail to meet. Inspect both positions and the dimensions driving them. |
| Ambiguous | Name the two sides. If more than one orientation fits, specify the edge direction or face mapping. |
| Continuity mismatch | The boundaries meet but fail the requested derivative check. Inspect the controls on both sides. |
| Unconstrained | Order `-1` records a free pair. The two sides can be apart. |

For a worked case, [split a block and join its two faces](../studio/join-volume-patches.html). The expected result is one C0 join between **U max** and **U min** with aligned V and W.

## Apply the reviewed plan

1. For an existing assembly, say whether to add a join, change a specific pair or replace the entire list.
2. Check the total number of proposed joins. Filtering the report or requesting another page leaves the complete plan intact.
3. Ask the Assistant to apply the reviewed joins. Request a fresh preview if the project or plan has changed. Choose **Multipatch → Check** and verify the resulting count. One **Undo** restores the previous assembly definition.

For geometry still to be built, use the [construction preview](review-edits.html#editing-examples). See [multipatch interfaces](../core/multipatch.html) for orientation and continuity conventions.
