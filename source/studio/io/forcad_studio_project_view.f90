! The live viewport, parked tabs and the project stream share the same settings.
! Only the project fields below cross the file boundary. No widgets or caches.
module forcad_studio_project_view
    use, intrinsic :: iso_c_binding, only: dp => c_double
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
    use forcad_core, only: frame_t => frame, world_frame, plane_xy, plane_xz, plane_yz
    use forcad_render, only: default_camera
    use forcad_studio_commands, only: default_viewport_layers, viewport_layer_count, viewport_shaded, viewport_wireframe
    use forcad_studio_mesh_section, only: mesh_section_settings, section_fixed
    use forcad_studio_sampling_policy, only: quality_settings_t
    use forcad_studio_scene, only: studio_scene_t
    use forcad_studio_view_options, only: view_options_t, project_options, personal_options, option_valid
    implicit none(type, external)
    private
    public :: read_project_view, write_project_view, restore_project_view

    integer, parameter, public :: mesh_exterior=0, mesh_lattice=1, mesh_layer=2

    type, public :: camera_lens
        logical :: perspective=.false.
        real(dp) :: sensor=36, focal=50  !! Horizontal sensor width and focal length, in mm.
        real(dp) :: target(3)=0, distance=0 !! Zero distance requests automatic framing.
    end type

    type, public :: viewport_display_t
        logical :: geometry=.true., meshes=.false., render=.false.
    end type

    type, public :: viewport_settings
        type(frame_t) :: camera_frame=world_frame
        type(camera_lens) :: lens
        real(dp) :: yaw=0, pitch=0, zoom=1, pan_x=0, pan_y=0
        integer :: grid_plane=plane_xy
        real(dp) :: grid_spacing=1
        logical :: working_views=.false., world_grid=.true.
        type(viewport_display_t) :: display
        integer :: viewport_style=viewport_shaded
        logical :: geometry_edges=.true., physical_knots=.false.
        logical :: layers(viewport_layer_count)=default_viewport_layers, temporary_points=.false.
        logical :: domain_layers(5)=[.true.,.true.,.true.,.false.,.false.]
        logical :: basis_legend=.true., basis_probe_guide=.true., basis_derivative=.false.
        integer :: knot_axis=1
        logical :: mesh_shaded=.true.
        integer :: mesh_view=mesh_exterior, mesh_layer_axis=3, mesh_layer_index=1
        type(mesh_section_settings) :: section
        type(view_options_t) :: options
        type(quality_settings_t) :: viewport_quality
    end type

contains

    ! Opening a fresh project or switching tabs never changes interaction policy.
    subroutine restore_project_view(live, saved)
        type(viewport_settings), intent(inout) :: live
        type(viewport_settings), optional, intent(in) :: saved
        type(viewport_settings) :: next

        if (present(saved)) next=saved
        next%options%value(personal_options)=live%options%value(personal_options)
        next%viewport_quality%auto_fps=live%viewport_quality%auto_fps
        next%viewport_quality%target_fps=live%viewport_quality%target_fps
        next%viewport_quality%refinement_mib=live%viewport_quality%refinement_mib
        live=next
    end subroutine

    logical function valid_view(v, scene) result(ok)
        type(viewport_settings), intent(in) :: v
        type(studio_scene_t), intent(in) :: scene
        integer :: i
        real(dp) :: angle

        ok=.false.
        if (.not.v%camera_frame%is_valid().or..not.v%section%fixed%is_valid()) return
        if (.not.all(ieee_is_finite([v%yaw,v%pitch,v%zoom,v%pan_x,v%pan_y,v%lens%target,v%lens%distance, &
            v%grid_spacing,v%section%distance,v%section%fraction,scene%center,scene%span,scene%radius]))) return
        if (v%zoom<=0.or.v%lens%distance<0.or.v%grid_spacing<=0.or.any(scene%span<=0).or.scene%radius<=0) return
        angle=default_camera%field_of_view(v%lens%sensor,v%lens%focal)
        if (angle<=0.or.angle>=acos(-1.0_dp)) return
        if (.not.any(v%grid_plane==[plane_xy,plane_xz,plane_yz])) return
        if (.not.any(v%viewport_style==[viewport_shaded,viewport_wireframe])) return
        if (v%knot_axis<1.or.v%knot_axis>3.or.v%mesh_view<mesh_exterior.or.v%mesh_view>mesh_layer) return
        if (v%mesh_layer_axis<1.or.v%mesh_layer_axis>3.or.v%mesh_layer_index<1) return
        if (v%section%mode<0.or.v%section%mode>section_fixed.or.v%section%fraction<0.or.v%section%fraction>1) return
        if (.not.v%viewport_quality%valid()) return
        do i=1,size(project_options)
            if (.not.option_valid(project_options(i),v%options%value(project_options(i)))) return
        end do
        ok=.true.
    end function

    subroutine write_project_view(unit, scene, v, status)
        integer, intent(in) :: unit
        type(studio_scene_t), intent(in) :: scene
        type(viewport_settings), optional, intent(in) :: v
        integer, intent(out) :: status
        logical :: layers(viewport_layer_count)

        ! Standalone documents have no camera until opened in a viewport.
        write(unit,iostat=status) 'VIEW',merge(1,0,present(v))
        if (status/=0.or..not.present(v)) return
        status=1
        if (.not.valid_view(v,scene)) return
        layers=v%layers
        if (v%temporary_points) layers(4)=.false.
        associate(q=>v%viewport_quality, lens=>v%lens, cut=>v%section)
            write(unit,iostat=status) merge(1,0,[scene%framed,lens%perspective,v%working_views,v%world_grid, &
                v%display%geometry,v%display%meshes,v%display%render,v%geometry_edges,v%physical_knots, &
                v%basis_legend,v%basis_probe_guide,v%basis_derivative,v%mesh_shaded,cut%exact,cut%positive,q%adaptive]), &
                merge(1,0,layers),merge(1,0,v%domain_layers),v%grid_plane,v%viewport_style,v%knot_axis, &
                v%mesh_view,v%mesh_layer_axis,v%mesh_layer_index,cut%mode,q%samples,q%render_samples, &
                scene%center,scene%span,scene%radius,v%camera_frame,lens%sensor,lens%focal,lens%target,lens%distance, &
                v%yaw,v%pitch,v%zoom,v%pan_x,v%pan_y,v%grid_spacing,cut%fixed,cut%distance,cut%fraction, &
                q%spacing,q%tolerance,v%options%value(project_options)
            if (status/=0) return
        end associate
    end subroutine

    subroutine read_project_view(unit, scene, v, status)
        integer, intent(in) :: unit
        type(studio_scene_t), intent(inout) :: scene
        type(viewport_settings), allocatable, intent(out) :: v
        integer, intent(out) :: status
        character(4) :: marker
        integer :: saved, flags(16), layers(viewport_layer_count), overlays(5)

        read(unit,iostat=status) marker,saved
        if (status/=0) return
        if (marker/='VIEW'.or.saved<0.or.saved>1) status=1
        if (status/=0.or.saved==0) return
        allocate(v)
        associate(q=>v%viewport_quality, lens=>v%lens, cut=>v%section)
            read(unit,iostat=status) flags,layers,overlays,v%grid_plane,v%viewport_style,v%knot_axis, &
                v%mesh_view,v%mesh_layer_axis,v%mesh_layer_index,cut%mode,q%samples,q%render_samples, &
                scene%center,scene%span,scene%radius,v%camera_frame,lens%sensor,lens%focal,lens%target,lens%distance, &
                v%yaw,v%pitch,v%zoom,v%pan_x,v%pan_y,v%grid_spacing,cut%fixed,cut%distance,cut%fraction, &
                q%spacing,q%tolerance,v%options%value(project_options)
            if (status/=0) return
            status=1
            if (any([flags,layers,overlays]<0).or.any([flags,layers,overlays]>1)) return
            if (.not.valid_view(v,scene)) return
            scene%framed=flags(1)==1
            lens%perspective=flags(2)==1
            v%working_views=flags(3)==1
            v%world_grid=flags(4)==1
            v%display=viewport_display_t(flags(5)==1,flags(6)==1,flags(7)==1)
            v%geometry_edges=flags(8)==1
            v%physical_knots=flags(9)==1
            v%basis_legend=flags(10)==1
            v%basis_probe_guide=flags(11)==1
            v%basis_derivative=flags(12)==1
            v%mesh_shaded=flags(13)==1
            cut%exact=flags(14)==1
            cut%positive=flags(15)==1
            q%adaptive=flags(16)==1
            v%layers=layers==1
            v%domain_layers=overlays==1
        end associate
        status=0
    end subroutine
end module forcad_studio_project_view
