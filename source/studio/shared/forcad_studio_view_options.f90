! Screen-space preferences are independent of project geometry and Undo.
module forcad_studio_view_options
    use, intrinsic :: iso_c_binding, only: dp=>c_double
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
    implicit none(type,external)
    private

    integer,parameter,public :: opt_orbit=1,opt_zoom=2,opt_idle=3,opt_minimum=4, &
        opt_rotate=5,opt_scale=6,opt_snap=7,opt_vertex=8, &
        opt_edge=9,opt_control=10,opt_handle=11,opt_edge_color=12, &
        opt_edge_width=13,opt_edge_alpha=14,opt_mesh_color=15,opt_mesh_width=16, &
        opt_mesh_alpha=17,opt_select_color=18,opt_select_width=19,opt_select_alpha=20, &
        opt_point_color=21,opt_shared_color=22,opt_point_size=23,opt_top=24, &
        opt_bottom=25,opt_grid_count=26,opt_grid_major=27,opt_grid_color=28, &
        opt_grid_width=29,opt_grid_alpha=30,opt_axes=31,opt_axes_x=32, &
        opt_axes_y=33,opt_labels=34,opt_nurbs=35
    ! Keep this explicit order stable within a project format. Never serialize user controls.
    integer, parameter, public :: project_options(*)=[opt_edge_color,opt_edge_width,opt_edge_alpha, &
        opt_mesh_color,opt_mesh_width,opt_mesh_alpha,opt_point_color,opt_shared_color,opt_point_size, &
        opt_top,opt_bottom,opt_grid_count,opt_grid_major,opt_grid_color,opt_grid_width,opt_grid_alpha, &
        opt_axes,opt_axes_x,opt_axes_y,opt_labels,opt_nurbs]
    integer, parameter, public :: personal_options(*)=[opt_orbit,opt_zoom,opt_idle,opt_minimum, &
        opt_rotate,opt_scale,opt_snap,opt_vertex,opt_edge,opt_control,opt_handle,opt_select_color, &
        opt_select_width,opt_select_alpha]

    character(16),parameter,public :: option_groups(*)=[character(16):: &
        'Navigation','Snap','Picking','Geometry edges','Mesh edges','Selection', &
        'Control points','Background','Grid','Grid lines','Axes','Trace & picking']
    integer,parameter,public :: option_first(*)=[ &
        opt_orbit,opt_rotate,opt_vertex,opt_edge_color,opt_mesh_color, &
        opt_select_color,opt_point_color,opt_top,opt_grid_count,opt_grid_color, &
        opt_axes,opt_nurbs,opt_nurbs+1]

    integer,parameter,public :: positive_field=1,inclusive_field=2,integer_field=3,color_field=4
    type,public :: view_option
        character(24) :: key
        character(21) :: label
        real(dp) :: initial,lower,upper
        integer :: kind
    end type
    ! Colors are packed 24-bit sRGB. Auto keeps the contrast-aware mesh ink.
    type(view_option),parameter,public :: view_fields(*)=[ &
        view_option('orbit_deg_px','Orbit (°/px)',0.006_dp*180/acos(-1.0_dp),0.0_dp,360.0_dp,positive_field), &
        view_option('zoom_factor','Zoom (×)',1.16_dp,1.0_dp,100.0_dp,positive_field), &
        view_option('settle_ms','Settle (ms)',200.0_dp,1.0_dp,60000.0_dp,integer_field), &
        view_option('minimum_percent','Min. resolution (%)',25.0_dp,1.0_dp,100.0_dp,integer_field), &
        view_option('rotation_step_deg','Rotate (°)',15.0_dp,0.0_dp,360.0_dp,positive_field), &
        view_option('scale_step','Scale (×)',0.1_dp,0.0_dp,huge(1.0_dp),positive_field), &
        view_option('snap_px','Snap radius (px)',14.0_dp,0.0_dp,256.0_dp,positive_field), &
        view_option('vertex_px','Vertex (px)',9.0_dp,0.0_dp,256.0_dp,positive_field), &
        view_option('edge_px','Edge (px)',7.0_dp,0.0_dp,256.0_dp,positive_field), &
        view_option('control_px','Control (px)',6.0_dp,0.0_dp,256.0_dp,positive_field), &
        view_option('handle_px','Handle (px)',67.0_dp,8.0_dp,512.0_dp,integer_field), &
        view_option('edge_color','Color',real(int(z'2f4250'),dp),0.0_dp,16777215.0_dp,color_field), &
        view_option('edge_width','Width (px)',0.95_dp,0.0_dp,64.0_dp,positive_field), &
        view_option('edge_opacity','Opacity (%)',18000.0_dp/255,0.0_dp,100.0_dp,inclusive_field), &
        view_option('mesh_color','Color or auto',-1.0_dp,-1.0_dp,16777215.0_dp,color_field), &
        view_option('mesh_width','Width scale (×)',1.0_dp,0.0_dp,64.0_dp,positive_field), &
        view_option('mesh_opacity','Opacity (%)',18000.0_dp/255,0.0_dp,100.0_dp,inclusive_field), &
        view_option('selection_color','Color',real(int(z'82ebff'),dp),0.0_dp,16777215.0_dp,color_field), &
        view_option('selection_width','Width scale (×)',1.0_dp,0.0_dp,32.0_dp,positive_field), &
        view_option('selection_opacity','Opacity (%)',100.0_dp,0.0_dp,100.0_dp,inclusive_field), &
        view_option('point_color','Control',real(int(z'8ec3ff'),dp),0.0_dp,16777215.0_dp,color_field), &
        view_option('shared_color','Shared',real(int(z'67e7d3'),dp),0.0_dp,16777215.0_dp,color_field), &
        view_option('point_radius','Radius (px)',3.4_dp,0.0_dp,32.0_dp,positive_field), &
        view_option('background_top','Top',real(int(z'17212e'),dp),0.0_dp,16777215.0_dp,color_field), &
        view_option('background_bottom','Bottom',real(int(z'0c141e'),dp),0.0_dp,16777215.0_dp,color_field), &
        view_option('grid_divisions','Target divisions',12.0_dp,1.0_dp,1024.0_dp,integer_field), &
        view_option('grid_major','Major every',5.0_dp,1.0_dp,1024.0_dp,integer_field), &
        view_option('grid_color','Color',real(int(z'648196'),dp),0.0_dp,16777215.0_dp,color_field), &
        view_option('grid_width','Width (px)',0.75_dp,0.0_dp,24.0_dp,positive_field), &
        view_option('grid_opacity','Opacity (%)',2800.0_dp/255,0.0_dp,100.0_dp,inclusive_field), &
        view_option('axes_size','Size (px)',22.0_dp,0.0_dp,512.0_dp,inclusive_field), &
        view_option('axes_left','From left (%)',0.0_dp,0.0_dp,100.0_dp,inclusive_field), &
        view_option('axes_bottom','From bottom (%)',0.0_dp,0.0_dp,100.0_dp,inclusive_field), &
        view_option('axes_labels','Labels (0/1)',1.0_dp,0.0_dp,1.0_dp,integer_field), &
        view_option('direct_nurbs','Direct NURBS',0.0_dp,0.0_dp,1.0_dp,integer_field)]

    type,public :: view_options_t
        real(dp) :: value(size(view_fields))=view_fields%initial
    contains
        procedure :: nurbs
        procedure :: rgb=>view_rgb
        procedure :: alpha=>view_alpha
    end type
    public :: option_valid,parse_view_color,view_hex

contains
    pure logical function nurbs(self)
        class(view_options_t),intent(in) :: self
        nurbs=self%value(opt_nurbs)>0
    end function

    pure logical function option_valid(i,value) result(valid)
        integer,intent(in) :: i
        real(dp),intent(in) :: value
        valid=ieee_is_finite(value)
        if(.not.valid)return
        valid=value>=view_fields(i)%lower.and.value<=view_fields(i)%upper
        if(view_fields(i)%kind==positive_field)valid=valid.and.value>view_fields(i)%lower
        if(view_fields(i)%kind==integer_field.or.view_fields(i)%kind==color_field)valid=valid.and.aint(value)==value
    end function

    pure function view_rgb(self,i) result(rgb)
        class(view_options_t),intent(in) :: self
        integer,intent(in) :: i
        integer :: rgb(3),n
        n=int(self%value(i))
        rgb=[ibits(n,16,8),ibits(n,8,8),ibits(n,0,8)]
    end function

    pure integer function view_alpha(self,i,base) result(alpha)
        class(view_options_t),intent(in) :: self
        integer,intent(in) :: i
        integer,intent(in),optional :: base
        integer :: scale
        scale=255
        if(present(base))scale=base
        alpha=nint(self%value(i)*scale/100.0_dp)
    end function

    pure function view_hex(value) result(text)
        real(dp),intent(in) :: value
        character(:),allocatable :: text
        character(7) :: hex
        if(value<0)then
            text='auto'
        else
            write(hex,'("#",z6.6)')int(value)
            text=hex
        end if
    end function

    logical function parse_view_color(text,value) result(ok)
        character(*),intent(in) :: text
        real(dp),intent(out) :: value
        integer :: n
        ok=text=='auto'
        value=-1.0_dp
        if(ok.or.len(text)/=7)return
        if(text(:1)/='#'.or.verify(text(2:),'0123456789ABCDEFabcdef')/=0)return
        read(text(2:),'(z6)')n
        value=real(n,dp)
        ok=.true.
    end function
end module forcad_studio_view_options
