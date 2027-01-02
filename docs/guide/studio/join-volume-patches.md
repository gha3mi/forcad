title: Join patches in a multipatch
category: Multipatch

A multipatch groups members of one kind. Define each join explicitly so Studio can check continuity and share mesh nodes.

| Members | Pair these boundaries | Check the orientation |
| --- | --- | --- |
| Curves | Start or end points | Confirm the intended endpoints coincide. |
| Surfaces | Edges | Compare both ends of each edge. Reverse the direction if they run oppositely. |
| Volumes | Faces | Compare the four corners. Account for swapped and reversed directions along the faces. |

## Join two volume patches

Create one volume assembly from two patches that share a face. To reproduce the example, [extrude a block](extrude-a-profile.html) and [split it](split-a-patch.html) halfway along U. Its lower and upper pieces share a face with aligned V and W directions.

1. Choose **Multipatch → New…** (**Ctrl+Shift+M**). Set **Patch type** to **Volume**, name the assembly and check both volumes under **Members**.
2. Under **Interfaces**, choose **Add**. Select the lower piece as **Patch A** and its **U max** boundary. Select the upper piece as **Patch B** and its **U min** boundary.
3. For this split, keep **Parametric** continuity at **Order 0** and leave the orientation boxes clear. Choose **Check interface**, then **Add interface**.
4. Choose **Check interfaces**. When the row reads **Passed**, choose **Create**. Select the new entry under **Scene → Multipatches** to see the member and interface counts.

If the check fails, select the interface and choose **Edit**. Verify the two boundary labels and the orientation of their tangential directions before checking again. [How interface orientation works](../core/multipatch.html)

To inspect the shared face in the viewport, turn on **Multipatch → Patch colors** and **Continuity**. A blue outline marks the C0 join. Hover over it to identify both faces, or click it to [edit the join](controls.html#inspect-a-multipatch).

**In Fortran**

[Register and verify the two volume patches in Fortran](../core/join-volume-patches.html). To generate a conforming mesh in Studio, [mesh the assembly](mesh-a-multipatch.html).
