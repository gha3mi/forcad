title: Mirror or pattern geometry

1. In the Scene tree, select a curve, surface, volume, or multipatch.
2. Open **Model → Copies** and choose the operation.

| Operation | Inputs |
| --- | --- |
| **Mirror** | A point on the mirror plane and its normal. For the YZ plane use the origin and normal `(1, 0, 0)`. |
| **Linear** | A displacement vector between consecutive instances and the number of additional copies. |
| **Circular** | A point on the rotation axis, its direction, the angle in degrees between instances, and the number of additional copies. Positive rotation follows the right-hand rule. |

Choose **Create copies**. Each assembly copy retains its internal joins. Copies remain independent, so each can be edited and meshed separately. **Undo** removes the complete pattern in one step.

For example, to space four instances uniformly around a shaft, select the original and make three circular copies with a 90° step.
