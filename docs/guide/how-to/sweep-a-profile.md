title: Sweep a profile along a curve
category: Construction

Sweep a tilted line around a circular path to make the side of an oblique cylinder. The line keeps its orientation as it travels.

1. Choose **Create → Circle**. Name it **Rail**, set **Center** to `(0, 0, 0)` and **Radius** to `2`, then choose **Create**.
2. Choose **Create → Line**. Name it **Edge**, set **Start** to `(2, 0, 0)` and the three end coordinates to `(3, 0, 1)`, then choose **Create**.
3. Choose **Create → From profiles → Sweep**. Select **Curve** as the **Input type**, **Edge** as the **Profile**, and **Rail** as the **Path**. Choose **Sweep**.

The upper end stays one unit farther along X and one unit higher along Z than the lower end throughout the turn. A surface profile swept along a curve produces a volume.

Pick an edge or a face before opening **Sweep** to use it as a profile. A picked edge can also serve as the path. **Set attachment point** specifies the point on the profile to place at the path start.

Choose an **Orientation** for the section.

| Mode | Behavior |
| --- | --- |
| Keep orientation | Translates the profile along the path and preserves its orientation exactly. |
| Minimum twist | Carries the profile around each bend with the smallest successive rotation between tangents. |
| Fixed reference | Uses a direction to control roll. Enter a vector, choose a frame axis, or use a preselected straight edge or vertex pair. The direction must stay away from every path tangent. |

For the two rotating modes, **Tolerance** controls the sampled approximation in model length units. Preview shows the start, middle and end sections. Split a path at sharp corners. For a closed path where minimum twist leaves a rotational seam, use a suitable fixed reference.


<figure class="doc-figure" markdown="1">

[![Oblique cylindrical surface with its lower circular rail and tilted line profile highlighted](../../media/sweep-circular-rail.webp)](../../media/sweep-circular-rail.webp)

<figcaption>The highlighted circle is the rail. The short highlighted line shows the profile joining the two offset circular edges.</figcaption>
</figure>

<span id="in-fortran"></span>
**Fortran equivalent.** [Sweep a curve along a path](../fortran/sweep-a-profile.html).
