title: Mirror or pattern geometry
category: Construction

1. Select the patches or multipatches to copy.
2. Open **Model → Copies** and choose **Mirror**, **Linear** or **Circular**.
3. Use the working frame or choose **Pick face** for a mirror or **Pick edge** for a pattern. Drag the handle to set the offset, spacing or angle, or type the value and press **Enter**. For patterns, set the number of additional copies first. A group of copies takes one Undo.

Choose **Step** for the distance or angle between copies, or **Total** for the span from the source to the last copy. **Custom** accepts a direction in the working frame. In a narrow window, switch between **Axis** (or **Plane**) and **Point** to edit the direction and its origin.

| Operation | Placement | Spacing |
| --- | --- | --- |
| **Mirror** | Pick a planar face or three noncollinear points. Alternatively, choose a frame plane or enter a point and a normal. | One reflected copy per source. |
| **Linear pattern** | Pick a straight edge or two points, choose a frame axis, or enter a direction and a signed distance. | A negative distance reverses the pattern. |
| **Circular pattern** | Pick a straight edge or two points, choose a frame axis, or enter an axis direction and a point on it. | Angles use degrees and the right-hand rule. **Full circle** spaces the copies evenly around the axis. |

The working frame sets the coordinate system for points and directions. Distance fields show the active display unit and accept scientific notation. When using picked geometry, the order of the points determines the direction.

## Link spacing to a parameter

For independent, linked source patches, define a Length such as `Pitch = 10 mm` or an Angle such as `Turn = 30°` under **Model → Parameters**. Choose **Step** or **Total** and enter `=Pitch` in the distance field or `=Turn` in the angle field. Changing the parameter moves all the copies. The copy count stays fixed.

The Assistant accepts the same names in `pattern_selection`, such as `"distance": "Pitch"` or `"angle": "Turn"`. Use numeric spacing for whole multipatches and independent copies.

## Multipatches and full circles

Each multipatch copy preserves its internal joins. If a copy fails, the status bar identifies it and the entire selection stays unchanged. For example, a 120° step places copy 3 back on the source. Choose **Full circle** with **2** additional copies for three distinct positions.

For eight equally spaced instances around a shaft, select its straight axis reference and the objects to repeat. Choose **Circular**, **Full circle** and **7** additional copies. The last copy lands at 315°.
