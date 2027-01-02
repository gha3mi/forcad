!> Headless rendering of native quads and CAD surfaces. Mutable state belongs to the caller.
module forcad_render

    use forcad_render_appearance, only: projection_box, projection_cylindrical, projection_planar, &
        projection_spherical, projection_triplanar, projection_uv, projection_uvw, channel_names, detail_fields, &
        material => surface_detail, max_ray_depth, texture_mapping => raster_mapping, default_mapping, surface_sample
    use forcad_render_camera, only: camera => viewport_camera, default_camera
    use forcad_render_environment, only: environment => environment_settings
    use forcad_render_image, only: image, default_image
    use forcad_render_job, only: frame_plan, renderer => render_session
    use forcad_render_lights, only: light => light_source, light_directional, light_disk, light_point, &
        light_rectangle, light_spot, max_area_samples
    use forcad_render_raster, only: raster => face_raster, raster_sample_counts, default_raster
    use forcad_render_scene, only: empty_scene, texture_transfer, ray_hit => visibility_hit, scene => visibility_index, &
        render_quad => visibility_quad, render_patch
    use forcad_render_shading, only: max_raster_exposure, max_raster_intensity, render_statistics => trace_counts, &
        render_settings, render_context, transfer_linear, transfer_srgb
    use forcad_render_texture, only: texture => raster_texture

    implicit none(type, external)
    private

    public :: frame_plan, renderer
    public :: camera, default_camera
    public :: environment
    public :: light, light_directional, light_disk, light_point, light_rectangle, light_spot, max_area_samples
    public :: image, render_settings, render_context
    public :: default_image, default_raster, default_mapping, empty_scene
    public :: max_raster_exposure, max_raster_intensity, projection_box, projection_cylindrical, projection_planar, &
        projection_spherical, projection_triplanar, projection_uv, projection_uvw, raster, raster_sample_counts, &
        material, scene, render_statistics, transfer_linear, transfer_srgb
    public :: channel_names, detail_fields, max_ray_depth, texture_mapping, texture
    public :: ray_hit, render_quad, render_patch, texture_transfer, surface_sample
end module forcad_render
