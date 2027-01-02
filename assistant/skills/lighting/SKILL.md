---
name: lighting
description: Set project lights, shadow masks and softness, procedural sky or panorama, key lighting, exposure and HDR output.
---

# Light a scene and adjust output

## Identify the light

Use `inspect_view` with `{}`. Read `lighting.sources`, `lighting.environment` and the current output. For more sources pass `next_offset` as `light_offset` with the first page's `design_revision` in `if_revision`. On a revision change refresh the relevant IDs. Distinguish a project source, the standard key and the environment before editing.

## Set a source

Use `set_light_source` with `create` and a name and kind, `edit` with ID and changed fields, or `remove` with ID. Preserve parameter expressions. Use a named frame or `camera_relative` with right, down and toward-viewer axes. Positions, area dimensions and cutoff use model units. Direction points away from the emitter. Choose linear RGB or temperature in kelvin per edit.

| Source | Intensity | Geometry |
| --- | --- | --- |
| Directional | lux | Direction |
| Point or spot | cd | Position, inverse-square falloff and optional cutoff. Spot adds direction and half angles in degrees |
| Rectangle or disk | cd/m² | Position and direction. Set width and height with up for a rectangle, width as diameter for a disk |

Enable `shadows` by source. Choose `casters` and `receivers` separately for surfaces, volumes and filled mesh faces. Translucent faces can still block direct light. Area size changes softness, samples change cost and noise. Keep zero tolerance for automatic precision unless a physical bias is justified.

## Set sky and output

- With `action: "environment"` omit the ID. Control background, diffuse and specular contribution independently. Use image zero for procedural sky or the inspected `available_image` for a panorama. If missing, ask for import under **View → Lighting → Environment → Map**. The procedural direction points toward the sun before rotation about World Z. Use `external_sun` to avoid double illumination from a separate sun.
- For the standard key and output use `set_material` with `action: "lighting"`. Give a camera direction toward the key or a point position and positive half-intensity range. Use HDR for RGB white balance gains, compression and linear or sRGB transfer. Exposure is in stops.

## Check

Read back the source ID, evaluated fields and expressions. Compare illumination with unchanged exposure before diagnosing a material problem. Check shadow masks and the latest completed frame's warnings.

## Example

Enable a procedural diffuse sky while leaving background visibility unchanged.

```json
{"name":"set_light_source","arguments":{"action":"environment","enabled":true,"image":0,"diffuse":true}}
```
