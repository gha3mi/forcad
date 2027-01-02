title: Sweep a profile along a curve
category: Create

Sweep a tilted line around a circular path to make the side of an oblique cylinder. The line keeps its orientation as it travels.

1. Choose **Create → Circle**. Name it **Rail**, set **Center** to `(0, 0, 0)` and **Radius** to `2`, then press **Enter**.
2. Choose **Create → Line**. Name it **Edge**, choose **XYZ**, set **Start** to `(2, 0, 0)` and the three end coordinates to `(3, 0, 1)`, then press **Enter**.
3. Clear the selection and choose **Create → Sweep**. Pick **Edge** as the profile and **Rail** as the path. Inspect the surface in the viewport and press **Enter**.

The upper end stays one unit farther along X and one unit higher along Z than the lower end throughout the turn. A surface profile swept along a curve produces a volume.

Pick an edge or a face before opening **Sweep** to use it as a profile. A picked edge can also serve as the path. Enable **Attach** to specify which point on the profile to place at the path start.

Choose the section orientation in the bar above the viewport.

| Mode | Behavior |
| --- | --- |
| Keep orientation | Translates the profile along the path and preserves its orientation exactly. |
| Minimum twist | Carries the profile around each bend with the smallest successive rotation between tangents. |
| Fixed reference | Uses a direction to control roll. Enter a vector, choose a frame axis, or pick a straight edge or two vertices. The direction must stay away from every path tangent. |

In a narrow window, **Fixed reference** groups the axis under **Direction** and the attachment and tolerance under **Settings**. For the two rotating modes, **Tol.** controls the approximation error in the displayed length unit. Split a path at sharp corners. For a closed path where minimum twist leaves a rotational seam, use a suitable fixed reference.

<span id="in-fortran"></span>
**In Fortran**

[Sweep a curve along a path](../core/sweep-a-profile.html).
