title: Materials and surface detail

A `material` describes how a face looks under illumination. A `texture` supplies values that can vary across that face. Keep the two separate so several finishes can reuse the same pixels.

## Compare three finishes

Run [the material example](https://github.com/gha3mi/forcad/blob/main/examples/render/example_material.f90) from the checkout root and open `build/material.png`.

```sh
pixi run -e gnu fpm run --features example-render,release --example example-material
```

<figure class="doc-figure" markdown="1">

![Three orange spheres with matte, metallic and translucent finishes in front of a cyan stripe](../../media/render/material.png)

<figcaption>All three spheres share one base color, a revolved profile and an 81 × 161 sampling grid. The cyan stripe shows through the right sphere.</figcaption>
</figure>

The first three entries of `finishes` describe the spheres. A fourth mesh supplies the stripe. The order of the materials matches the order of the meshes passed to `model%build`.

| Sphere | Parameter to change | What to look for |
| --- | --- | --- |
| Left | Reduce `roughness` from 0.9 to 0.35. | A narrower highlight. Compare with the metallic sphere at the same roughness. |
| Middle | Reduce `metallic` from 1 to 0. | The color of the highlight changes. |
| Right | Increase `opacity` from 0.35 to 1. | The stripe disappears behind the sphere. |

Move the previous PNG before each run. To vary color across a single material, try [mapping a generated tile](textures.html#compare-uv-and-planar-mapping).

## Set optical properties

Use keyword arguments and check `finish%is_valid()` after constructing a material from external input. Render takes fractions for controls that [Studio](../studio/appearance.html) displays as percentages.

| Field | Range | Effect |
| --- | --- | --- |
| `rgb` | Three sRGB codes, 0–255 | Base color before lighting. |
| `roughness`, `metallic` | 0–1 | Spread the highlight and control the metallic response. |
| `specular`, `anisotropy`, `clearcoat` | 0–1 | Adjust highlight strength, directionality and the coat layer. |
| `opacity` | 0–1 | Blend with the surface behind this one. |
| `reflection`, `transmission` | 0–1 | Trace reflected or transmitted light from other faces in the scene. |
| `ior` | 1–4 | Refractive index used at the boundary. |
| `ray_depth` | 1 to `max_ray_depth` | Limit the subsequent scene hits for reflection and transmission. |

A sharp specular highlight can come from the light itself. To see the image of another object in a polished floor, set `reflection` above zero and include that object in the visibility index. See the [one-pixel mirror](lighting.html#reflect-another-surface).

## Choose a boundary

Use `boundary=0` for a thin sheet. The transmitted direction stays parallel to the incident ray. Use `boundary=1` for a closed volume with a positive object ID. Index the whole exterior so a ray can enter and leave through different sides.

For example, in a model measured in millimetres, the following tint retains 50% of red, 80% of green and all of blue over 10 mm of travel inside the material, before accounting for interface losses.

```fortran
finish = material(transmission=1.0_dp, ior=1.5_dp, boundary=1, &
                  tint=[0.5_dp, 0.8_dp, 1.0_dp], absorption_distance=10.0_dp)
```

Zero absorption distance disables attenuation. The solver follows one dielectric medium at a time. Nested or intersecting transparent solids, missing exits and ambiguous crossings can set `image%unsupported` or `raster%unsupported_boundary`. Check the [render diagnostics](output.html#check-the-result) before relying on the output. Direct shadows test visibility to each light. They do not model colored transmission through glass.

## Add a map

Use the [texture channels](textures.html#use-a-texture-as-material-data) for roughness, metallic, opacity, emission, height and normal data. Set `albedo=.false.` when an image supplies material data only. Height and normal maps change the shading. They leave the silhouette, cell IDs and [pick coordinates](camera.html#pick-a-native-cell) unchanged.
