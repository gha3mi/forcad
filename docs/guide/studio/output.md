title: Camera and frame output in Studio
category: Reference

For a record of the current workspace use **Project → Screenshot**. To capture just the viewport from a script, use [`--viewport-only`](cli.html#choose-a-camera-and-capture-an-image). To control sampling and radiance, [trace a still](#trace-a-still-image) or [export an orbit](#export-a-camera-orbit).

## Set the camera lens

In **View → Camera**, click **Camera lens** below **Isometric view**. Keep **Orthographic** for parallel edges or choose **Perspective** to make distant objects appear smaller.

- **Lens** sets the sensor width and focal length in millimeters. Edit **FOV** to specify the horizontal angle in degrees instead. For example, a 36 mm sensor and an 18 mm focal length give a 90° field of view.
- **Eye** and **Target** position the camera and its aim point in World coordinates using model units.
- **Up** sets the vertical direction in World coordinates. Use a vector that is not parallel to the viewing direction.

Press **Enter** or leave a field to update the view. Camera changes stay in the current tab and leave geometry and Undo history unchanged. Press **Ctrl+S** to [save the camera with the project](save-project.html#what-follows-the-project), even if the tab shows no asterisk.

## Trace a still image

1. Turn on **Geometry** and **Render** and choose **Shaded**. Frame the model before starting.
2. Open **View → Camera lens → Output**. Set **Samples** per pixel, **Bounces** for diffuse light and **Scale** for the output dimensions. For a quick direct-light check, use one sample and zero bounces.
3. Choose **Trace**. Watch the sample count in the status bar. Use **Screenshot** when the image finishes. This saves the traced view without the interface. Check **HDR file** on **Output** to preserve linear radiance in a Radiance `.hdr` file instead of the displayed PNG.
4. Choose **Exit** to return to modeling. **Stop**, a camera move or a scene edit discards the current image. Changing exposure can reuse the accumulated light.

For a repeatable comparison, keep the viewpoint, dimensions and seed fixed. Trace one direct-light pass, then change only the sample count to 16. Look at an area-light shadow or a rough reflection. More samples should reduce noise without changing the model or camera. [Check lighting](appearance.html#adjust-project-lighting) if the first image is uniformly dark.

Studio prepares the scene on the main thread. In OpenMP builds it can then sample in the background. Stop and screenshot requests take effect between packets. If the texture snapshot would exceed the available budget, Studio processes one packet at a time on the main thread with the same image settings.

| Setting | Effect |
| --- | --- |
| Samples and bounces | More samples reduce noise. Use 1–8 bounces for light reflected by nearby surfaces, including emissive textures. Zero keeps direct lighting and the material’s reflection and transmission settings. |
| Scale | Multiply both dimensions by 1–8. Doubling scale needs four times the pixels. Reduce scale if the image exceeds the memory budget. |
| Limits | Set a sampling time in seconds or an estimated RMS error in linear RGB, expressed as a percentage of 1. Zero disables that limit. The error check starts after four samples. The first limit reached ends the run. Allow time for at least one complete pass. |
| Seed | Keep the same seed, view and sample count for repeatable comparisons. Disable time and error limits when comparing fixed sample counts. |
| Focus | In **Perspective**, enter the aperture diameter and focus distance in model units. Zero aperture keeps a pinhole camera. Zero focus targets the camera’s aim point. Picking uses the geometric camera. |
| AO radius | With zero diffuse bounces, darken ambient light near neighboring faces within this distance. Zero disables ambient occlusion. |

## Sample and reconstruct

**View → Camera lens → Sample** controls optional quality trade-offs. Leave **Light rays**, **Pilot spp** and **Stratify** at zero with **Raw** selected for the reference image.

* **Light rays** limits the number of quadrature points evaluated per area light on a diffuse path. Zero uses all points. A smaller budget trades shadow and highlight noise for time.
* **Pilot spp** allocates samples to 4 × 4 pixel tiles. Set **Limits → Error** above zero and disable the time limit. Use at least four pilot samples and no more than the maximum sample count. Pilot samples add work and do not enter the final mean.
* **Stratify** set to 1 spreads draws over the sample interval. Square sample counts such as 4, 9 and 16 also distribute pairs across a two-dimensional grid. The result changes with the seed.
* **Spatial** filters noisy diffuse pixels within surface boundaries. **Temporal** also uses a matching point from the previous raw orbit frame. The first frame and stills use only spatial information. These filters require complete passes. An HDR screenshot always preserves raw radiance.

## Export a camera orbit

1. Set the view, lighting and **Output** scale. Choose **View → Camera lens → Orbit**.
2. Enter **Frames**, the frame rate numerator (**FPS num**) and the signed angle in degrees. In **Timing**, set **FPS den** to 1 for integer rates or use 30000 over 1001 for approximately 29.97 FPS. For a seamless loop, use 360 degrees with **Endpoint** set to 0.
3. The camera normally turns around its up axis through its target. Edit **Axis** and **Pivot** for a fixed World axis through another point. **Shift** adds a World displacement over the sequence. Pivot and shift use model units. Return to camera-relative motion with **Timing → Camera axis** set to 1.
4. Choose **Play** to check motion in the viewport. Playback may skip late frames. **Stop** returns to the starting view without editing the model.
5. Enable **Geometry**, **Render** and **Shaded** and set the time limit to zero. **Export** shows the approximate output size and asks for a parent directory. Studio creates a new subdirectory for each export.
6. **Pause** and **Resume** keep the current session. Stop before changing output settings. Editing the scene or changing the camera ends the session. Completed files remain. Restarting creates a new sequence.

Each frame has a raw Radiance HDR file, a separate filtered HDR if enabled and a CSV completion record. The record includes time, seed, camera, sample counts and document revisions. Only consume frames with a completion record. The project file does not store motion settings or an export checkpoint.
