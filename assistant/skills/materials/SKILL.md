---
name: materials
description: Assign or edit local and shared materials, bind parameters, place images and procedural fields and control reflection or transmission.
---

# Apply finishes and map textures

## Choose the scope

Use `inspect` with scope `materials` and match `material_id` on the target. Check case-sensitive names, `bindings` and existing users. Use `set_selection` for multiple whole patches or multipatches and one `set_material` call for the group. Overlaps change once.

- Curves accept local RGB, opacity or reset. With no action edit unlinked appearance only. RGB and opacity are bytes. Metallic and roughness are percentages for surfaces and volumes.
- Use `create` to name and assign a finish, `assign` for an existing name, or `detach` to retain local values. A face override requires a single volume and face 1–6. Face material ID zero inherits the base. A whole reset also clears face links.
- `edit`, `bind` and `rename` act on a named definition across all users. Remove only unused names. A literal removes its link. Bind using the inspected parameter ID. Use Numbers for percentages and multipliers, a Length for absorption distance, an Angle for rotation and the appropriate quantity for each tile dimension. Changing projection can drop incompatible links.

## Map a texture

Use action `texture` on a named material. Reuse an inspected `texture.id` as `texture_id`, omit it to adjust placement or use zero alone to clear. If missing, ask for import under **View → Material → Texture**. Never invent IDs or pass paths.

- For UV use normalized face coordinates. For a shared planar, box or triplanar projection use physical lengths. Cylindrical and spherical U measure turns from X toward Y. V is local Z length or south-to-north fraction respectively. Tile sizes control repeats. Offsets count tiles and rotations use degrees.
- For spatial placement choose a fixed frame, `patch_local` per patch or a moving `multipatch_id` with optional member `anchor_patch`. Check `anchor_valid` and `seam_warning` after changes.
- A procedural `field` replaces the image input. Map u and v to linear intensity in [0,1]. Use Number parameters, for example `frac(Bands*u)`. Check `texture.parameters`. For `uvw`, normalized coordinates belong to each volume and w is zero on surfaces. Omit image, frame and tile controls.
- Detail maps share the placement. For packed data turn off `albedo` and choose property channels. Roughness and metallic maps replace base values. Opacity multiplies the base. Normal and height change shading only. Emission does not light neighbors.

## Check

Verify affected users, links and material channels. Distinguish specular, anisotropy and clearcoat from traced reflection. Transmission acts on the remainder after reflection. Use thin sheets for straight-through rays or closed boundaries only on whole volumes without conflicting face overrides. Check IOR, tint, absorption distance and ray depth. Verify rendered warnings before claiming optical behavior.

## Example

Edit a previously confirmed shared material, with permission to affect all its users.

```json
{"name":"set_material","arguments":{"action":"edit","name":"Panel finish","metallic":35,"roughness":28}}
```
