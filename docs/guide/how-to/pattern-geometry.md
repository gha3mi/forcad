title: Mirror or pattern geometry

1. Select the patches or multipatches to copy. To use geometry as a reference, include the face, edge or points in the selection.
2. Open **Model → Copies** and choose **Mirror**, **Linear pattern** or **Circular pattern**.
3. Choose a placement and, for a pattern, the number of **additional copies**. The original stays in place.

| Operation | Placement | Spacing |
| --- | --- | --- |
| **Mirror** | Pick a planar face or three noncollinear points. Alternatively, choose a frame plane or enter a point and a normal. | One reflected copy per source. |
| **Linear pattern** | Pick a straight edge or two points, choose a frame axis, or enter a displacement vector. | Enter the step between copies or the total extent from the source to the last copy. Signed distances allow both directions. |
| **Circular pattern** | Pick a straight edge or two points, choose a frame axis, or enter an axis direction and a point on it. | Enter a signed step or total angle in degrees, or choose **Full circle**. Positive rotation follows the right-hand rule. |

For numeric placement, **Frame** sets the coordinate system for points and directions. Distance fields show the active display unit and accept scientific notation. When using picked geometry, the order of the points determines the direction.

Choose **Preview** to check the copies in the viewport, then **Apply** to create them. Each multipatch copy preserves its internal joins. **Undo** removes all copies from that Apply in one step.

For eight equally spaced instances around a shaft, select its straight axis reference and the objects to repeat. Choose **Circular pattern**, **Full circle** and **7** additional copies. The last copy lands at 315°.
