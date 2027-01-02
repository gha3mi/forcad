module forcad_studio_commands
    implicit none(type, external)
    private

    integer, parameter, public :: project_ribbon_tab=0, create_ribbon_tab=1, model_ribbon_tab=2, patch_ribbon_tab=3
    integer, parameter, public :: multipatch_ribbon_tab=4, mesh_ribbon_tab=5, view_ribbon_tab=6

    integer, parameter, public :: reset_controls_command = 1
    integer, parameter, public :: screenshot_command = 2
    integer, parameter, public :: import_iges_command = 3
    integer, parameter, public :: isometric_view_command = 10
    integer, parameter, public :: zoom_in_command = 11
    integer, parameter, public :: zoom_out_command = 12
    integer, parameter, public :: restore_layout_command = 13
    integer, parameter, public :: front_view_command = 14
    integer, parameter, public :: top_view_command = 15
    integer, parameter, public :: select_tool_command = 16
    integer, parameter, public :: orbit_tool_command = 17
    integer, parameter, public :: shaded_layer_command = 18
    integer, parameter, public :: wireframe_layer_command = 19
    integer, parameter, public :: reset_probe_command = 22
    integer, parameter, public :: control_net_layer_command = 23
    integer, parameter, public :: parameter_grid_command = 25
    integer, parameter, public :: basis_support_command = 27
    integer, parameter, public :: basis_u_command = 30
    integer, parameter, public :: basis_v_command = 31
    integer, parameter, public :: basis_w_command = 32
    integer, parameter, public :: basis_du_command = 33
    integer, parameter, public :: basis_dv_command = 34
    integer, parameter, public :: basis_dw_command = 35
    integer, parameter, public :: knots_u_command = 40
    integer, parameter, public :: knots_v_command = 41
    integer, parameter, public :: knots_w_command = 42
    integer, parameter, public :: insert_knot_command = 50
    integer, parameter, public :: remove_knot_command = 51
    integer, parameter, public :: about_command = 70
    integer, parameter, public :: interaction_guide_command = 71
    integer, parameter, public :: close_window_command = 80
    integer, parameter, public :: minimize_window_command = 81
    integer, parameter, public :: maximize_window_command = 82
    integer, parameter, public :: fullscreen_command = 83
    integer, parameter, public :: show_knots_command = 90
    integer, parameter, public :: show_basis_command = 91
    integer, parameter, public :: show_inspector_command = 94
    integer, parameter, public :: close_panel_command_base = 110
    integer, parameter, public :: toggle_panel_command_base = 120
    integer, parameter, public :: toggle_inspector_command=toggle_panel_command_base+8
    integer, parameter, public :: workspace_panels(*) = [1,4,5,6,8]
    integer, parameter, public :: close_domain_command = close_panel_command_base+5
    integer, parameter, public :: close_basis_command = close_panel_command_base+6
    integer, parameter, public :: close_inspector_command = close_panel_command_base+8
    integer, parameter, public :: toggle_parameter_panels_command = 130
    integer, parameter, public :: select_curve_command = 150
    integer, parameter, public :: select_surface_command = 151
    integer, parameter, public :: select_volume_command = 152
    integer, parameter, public :: inspector_section_command_base = 159
    integer, parameter, public :: reset_presentation_command = 170
    integer, parameter, public :: clean_display_command = 180
    integer, parameter, public :: control_structure_command = 181
    integer, parameter, public :: wireframe_display_command = 182
    integer, parameter, public :: shaded_edges_display_command = 184
    integer, parameter, public :: shaded_display_command = 185
    integer, parameter, public :: geometry_edges_command = 186
    integer, parameter, public :: viewport_shaded=1, viewport_wireframe=2
    integer, parameter, public :: viewport_style_count=viewport_wireframe
    integer, parameter, public :: viewport_style_commands(viewport_style_count)=[ &
        shaded_display_command,wireframe_display_command]
    character(len=18), parameter, public :: viewport_style_names(viewport_style_count)=[character(len=18):: &
        'Shaded','Wireframe']
    integer, parameter, public :: find_command = 190
    integer, parameter, public :: show_assistant_command = 191
    integer, parameter, public :: edit_controls_command = 192
    integer, parameter, public :: undo_patch_command = 193
    integer, parameter, public :: redo_patch_command = 338
    integer, parameter, public :: elevate_degree_command = 194
    integer, parameter, public :: reduce_degree_command = 195
    integer, parameter, public :: add_patch_command = 196
    integer, parameter, public :: edit_knot_values_command = 197
    integer, parameter, public :: edit_interval_command = 198
    integer, parameter, public :: edit_interval_axis_base = 199
    integer, parameter, public :: toggle_patch_visibility_command = 203
    integer, parameter, public :: fit_scene_command = 204
    integer, parameter, public :: fit_selection_command = 205
    integer, parameter, public :: new_multipatch_command = 206
    integer, parameter, public :: edit_multipatch_command = 207
    integer, parameter, public :: validate_multipatch_command = 208
    integer, parameter, public :: remove_multipatch_command = 209
    integer, parameter, public :: export_iges_command = 210
    integer, parameter, public :: color_command = 211
    integer, parameter, public :: translucent_command = 212
    integer, parameter, public :: transform_command = 213
    integer, parameter, public :: snap_command = 214
    integer, parameter, public :: canvas_command = 215
    integer, parameter, public :: pick_mode_base = 216
    integer, parameter, public :: export_vtk_command = 220
    integer, parameter, public :: back_view_command = 221
    integer, parameter, public :: bottom_view_command = 222
    integer, parameter, public :: left_view_command = 223
    integer, parameter, public :: right_view_command = 224
    integer, parameter, public :: inspect_patch_command = 225
    integer, parameter, public :: viewport_layer_base = 226
    integer, parameter, public :: parameter_lines_layer=5, viewport_layer_count=parameter_lines_layer
    logical,parameter,public :: default_viewport_layers(viewport_layer_count)=[.true.,.false.,.false.,.false.,.false.]
    logical,parameter :: control_layers(viewport_layer_count)=[.true.,.false.,.true.,.true.,.true.]
    logical,parameter,public :: display_layer_presets(viewport_layer_count,2)= &
        reshape([default_viewport_layers,control_layers],[viewport_layer_count,2])
    integer, parameter, public :: basis_legend_command = 233
    integer, parameter, public :: basis_probe_command = 234
    integer, parameter, public :: world_grid_command = 235
    integer, parameter, public :: fit_around_panels_command = 236
    integer, parameter, public :: domain_details_command = 237
    integer, parameter, public :: domain_reset_command = 238
    integer, parameter, public :: domain_probe_command = 239
    integer, parameter, public :: basis_functions_command = 240
    integer, parameter, public :: basis_derivative_command = 241
    integer, parameter, public :: domain_zoom_out_command = 242
    integer, parameter, public :: domain_zoom_in_command = 243
    integer, parameter, public :: apply_interval_command = 244
    integer, parameter, public :: translate_geometry_command = 250
    integer, parameter, public :: rotate_geometry_command = 251
    integer, parameter, public :: scale_geometry_command = 252
    integer, parameter, public :: affine_geometry_command = 253
    integer, parameter, public :: refine_command = 254
    integer, parameter, public :: domain_select_command = 255
    integer, parameter, public :: domain_insert_command = 256
    integer, parameter, public :: domain_remove_command = 257
    integer, parameter, public :: domain_split_command = 258
    integer, parameter, public :: transform_apply_command = 261
    integer, parameter, public :: transform_done_command = 262
    integer, parameter, public :: transform_exact_base = 264
    integer, parameter, public :: primitive_command = 280
    integer, parameter, public :: arc_command = 284
    integer, parameter, public :: project_duplicate_command = 290
    integer, parameter, public :: project_rename_command = 291
    integer, parameter, public :: project_remove_command = 292
    integer, parameter, public :: project_isolate_command = 293
    integer, parameter, public :: project_show_all_command = 294
    integer, parameter, public :: project_expand_command = 295
    integer, parameter, public :: project_collapse_command = 296
    integer, parameter, public :: project_show_branch = 297
    integer, parameter, public :: project_hide_branch = 298
    integer, parameter, public :: project_hide_selection_command = 299
    integer, parameter, public :: construction_command = 300
    integer, parameter, public :: extrude_command = construction_command
    integer, parameter, public :: revolve_command = 301
    integer, parameter, public :: sweep_command = 302
    integer, parameter, public :: loft_command = 303
    integer, parameter, public :: home_command = 310
    integer, parameter, public :: new_project_command = 311
    integer, parameter, public :: open_project_command = 312
    integer, parameter, public :: save_project_command = 313
    integer, parameter, public :: save_as_command = 314
    integer, parameter, public :: units_command = 315
    integer, parameter, public :: resume_project_command = 317
    integer, parameter, public :: sample_project_command = 318
    integer, parameter, public :: project_folder_command = 319
    integer, parameter, public :: split_patch_command = 321
    integer, parameter, public :: extract_patch_command = 322
    integer, parameter, public :: reverse_patch_command = 323
    integer, parameter, public :: snap_off_command = 324
    integer, parameter, public :: snap_vertex_command = 325
    integer, parameter, public :: snap_closest_command = 326
    integer, parameter, public :: generate_mesh_command = 327
    integer, parameter, public :: mesh_edges_command = 328
    integer, parameter, public :: export_mesh_command = 329
    integer, parameter, public :: mesh_pick_command = 330
    integer, parameter, public :: geometry_display_command = 331
    integer, parameter, public :: physical_knots_command = 332
    integer, parameter, public :: mesh_shaded_command = 333
    integer, parameter, public :: diagnose_with_ai_command = 335
    integer, parameter, public :: pick_controls_command = 336
    integer, parameter, public :: clear_selection_command = 337
    integer, parameter, public :: measure_geometry_command = 339
    integer, parameter, public :: mesh_patch_counts_command = 340
    integer, parameter, public :: scene_exit_isolation_command = 341
    integer, parameter, public :: scene_reveal_command = 342
    integer, parameter, public :: scene_select_mesh_source_command = 343
    integer, parameter, public :: box_selection_command = 344
    integer, parameter, public :: lasso_selection_command = 345
    integer, parameter, public :: extract_section_command = 346
    integer, parameter, public :: extract_face_command = 347
    integer, parameter, public :: extract_edge_command = 407
    integer, parameter, public :: bezier_command = 408, fit_bspline_command = 409, fit_nurbs_command = 410
    integer, parameter, public :: radial_command = 411, nurbs_command = 412
    integer, parameter, public :: sketch_command = 413, sketch_edge_command = 414
    integer, parameter, public :: toggle_assistant_command = 348
    integer, parameter, public :: toggle_patch_inspection_command = 349
    integer, parameter, public :: mesh_target_size_command = 350
    integer, parameter, public :: import_project_command = 351
    integer, parameter, public :: copy_geometry_command = 352
    integer, parameter, public :: paste_geometry_command = 353
    integer, parameter, public :: close_project_tab_command = 354
    integer, parameter, public :: auto_fps_command = 355
    integer, parameter, public :: mesh_sizing_command = 356
    integer, parameter, public :: pick_multipatch_command = 357
    integer, parameter, public :: insert_assembly_knot_command = 358
    integer, parameter, public :: elevate_assembly_degree_command = 359
    integer, parameter, public :: export_fortran_command = 360
    integer, parameter, public :: deform_command = 362
    integer,parameter,public :: mirror_command=371,linear_pattern_command=372,circular_pattern_command=373
    integer,parameter,public :: fill_surface_command=374,fill_volume_command=375,fillet_command=376,chamfer_command=377
    integer,parameter,public :: frame_choice_command=378,frame_create_command=379,frame_align_command=380,frame_normal_command=381
    integer,parameter,public :: snap_grid_command=382,grid_spacing_command=383,control_drag_base=384
    integer,parameter,public :: interface_guides_command=389,patch_colors_command=390,interface_issues_command=391
    integer,parameter,public :: inspect_design_command=392,edit_dimension_command=393
    integer,parameter,public :: camera_lens_command=394,lighting_command=395
    integer,parameter,public :: interaction_options_command=398,appearance_options_command=399,snap_options_command=400
    integer,parameter,public :: meshes_display_command=396,render_display_command=397
    integer,parameter,public :: mesh_sets_command=423,field_view_command=424,field_probe_command=425
    integer,parameter,public :: simulation_run_command=426,simulation_stop_command=427,simulation_accept_command=428
    integer,parameter,public :: simulation_manual_command=429,simulation_automatic_command=430,simulation_deferred_command=431
    integer,parameter,public :: simulation_status_command=432
    integer,parameter,public :: sampling_command=401,direct_nurbs_command=402,lighting_output_command=403
    character(7), parameter, public :: snap_modes(*)=[character(7)::'off','vertex','closest','grid']
    integer, parameter, public :: snap_commands(*)=[snap_off_command,snap_vertex_command,snap_closest_command,snap_grid_command]
    integer,parameter,public :: vertex_snap=2,closest_snap=3,grid_snap=4
    character(9),parameter,public :: control_drag_names(0:4)=[character(9)::"Free","X","Y","Z","XY plane"]
    logical,parameter,public :: control_free_axes(3,0:4)=reshape([.true.,.true.,.true., &
        .true.,.false.,.false., .false.,.true.,.false., .false.,.false.,.true., .true.,.true.,.false.],[3,5])
    type, public :: studio_sample
        character(16) :: key
        character(24) :: title
        integer :: command
        character(64) :: description
    end type studio_sample

    type(studio_sample), parameter, public :: studio_samples(*)=[ &
        studio_sample('chess','Chess',sample_project_command,'Change RookHeight to resize all four rooks'), &
        studio_sample('robot','Robotic Arm',415,'Pose the gripper with the arm controls in Parameters'), &
        studio_sample('formula','Formula 1 Car',416,'Adjust RearFlap to change the rear wing angle'), &
        studio_sample('villa','Modern Villa',420,'Turn on Render for the interior lights and adjust the shades'), &
        studio_sample('guitar','Electric Guitar',421,'Change BodyWidth to reshape the carved body'), &
        studio_sample('station','Space Station',422,'Turn the solar arrays with ArrayTilt in Parameters') ]
end module forcad_studio_commands
