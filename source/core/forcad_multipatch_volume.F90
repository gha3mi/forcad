! author: Seyed Ali Ghasemi
!> license: BSD 3-Clause
!> Topology, continuity constraints, and assembly data for volume patches.
!!
!! Patches remain complete [[nurbs_volume]] mappings. Connections identify
!! oriented boundary surfaces and validate both tangential trace spaces after
!! the requested reversal, axis exchange, and flips.
!! [[nurbs_multipatch_volume:cmp_dof_map]] merges controls paired by recorded
!! matching \(C^0\) face topology with interpolatory normal endpoints.
!! [[nurbs_multipatch_volume:cmp_dof_constraint]] couples nested faces at order
!! zero and supplies normal-derivative equations on matching spaces through order
!! \(0\le n\le\min(p_{n,A},p_{n,B})\). A compact geometric connection uses the
!! separable map
!! \(\Phi(\boldsymbol\tau,\eta)=(T\boldsymbol\tau,\phi(\eta))\). A general
!! connection supplies tensor-product Bernstein fields for every normal
!! derivative of all three mapped coordinates and, for rational patches, every
!! derivative of a nonvanishing projective factor. The assembled \(G^n\)
!! equations therefore include tangentially varying normal jets, mixed
!! derivatives, and the complete projective product rule.
!!
!! Global elements are ordered by patch insertion and then by each volume's
!! direction-1-fastest active-span ordering. The type supplies topology and
!! assembly metadata but does not assemble or solve a physical model.
!!
!! Unmerged scalar control variables are concatenated by patch,
!! \(\mathbf q=[(\mathbf q^{(1)})^T,\ldots]^T\). An order-zero interface may be
!! represented by the compact map from
!! [[nurbs_multipatch_volume:cmp_dof_map]] only when its normal endpoints are
!! interpolatory. General unclamped traces and higher continuity are returned as
!! \(\mathbf A\mathbf q=\mathbf0\) in one-based CSR form. Face reversal,
!! tangential-axis exchange, and flips are applied before equations are formed.
!! Raw rows act on polynomial coefficients or homogeneous rational controls.
!! Rational scalar fields require weighted numerator controls \(w_iq_i\),
!! together with a compatible denominator.
module forcad_multipatch_volume

    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
    use, intrinsic :: iso_fortran_env, only: int64
    use forcad_utils, only: coordinate_frame, disjoint_set_union, disjoint_set_map, invalid_frame
    use forcad_kinds, only: rk
    use forcad_multipatch, only: mesh_axis_conflict, resolve_mesh_cells
    use forcad_multipatch, only: multipatch_connection, multipatch_growth_capacity, check_new_patch
    use forcad_multipatch, only: check_assembly, check_stored_connection, check_candidate_connection
    use forcad_multipatch, only: constraint_rows, valid_multipatch, interface_sampling, sampling_bounds, sample_count
    use forcad_utils, only: boundary_index
    use forcad_multipatch, only: opposite_side, check_sample_axes, sampling_limit, check_mesh_conformity
    use forcad_multipatch, only: plan_member_split, rebuild_split_interfaces, wrapped_split, invalid_counts
    use forcad_multipatch, only: missing_data, unsupported_export, check_export_extent, export_size_error, check_line_extent
    use forcad_multipatch, only: resolve_patch_interface, record_connection, require_patches
    use forcad_multipatch, only: multipatch_dof_map, multipatch_dof_offsets, assemble_design_gradient, interface_quadrature
    use forcad_multipatch, only: multipatch_elements, element_layout, multipatch_element_ids, requested
    use forcad_nurbs_construction, only: extrude
    use forcad_nurbs_surface, only: nurbs_surface
    use forcad_nurbs_volume, only: nurbs_volume, transform_volume_set
    use forcad_utils, only: active_span_count, export_vtk_legacy,boundary_axes
    use fordebug, only: debug, debug_error

    implicit none

    private
    public :: nurbs_multipatch_volume
    public :: join_structured_mesh
    public :: structured_mesh_part, check_volume_mesh_joins, join_volume_mesh, volume_mesh_matches
    public :: build_block_volume
    public :: radial_volume_station, build_radial_volume, radial_core_count, radial_sector_count
    integer, parameter :: radial_core_count=4, radial_sector_count=8

    type :: structured_mesh_part
        integer :: samples(3)=1 !! Sample counts along each parameter axis.
        real(rk), allocatable :: points(:,:) !! Native (node, coordinate) array.
        integer, allocatable :: cells(:,:) !! One-based (cell, local node) indices.
    end type structured_mesh_part

    type :: indexed_box
        integer :: lower(3), upper(3)
    end type indexed_box

    !> Radius at an axial Z station in the local XY frame of a radial volume.
    type :: radial_volume_station
        real(rk) :: z=0.0_rk
        real(rk) :: radius=0.0_rk
        ! Radius of the middle quadratic control section for the span ending here.
        ! Zero uses the linear midpoint. The first level has no preceding span.
        real(rk) :: control_radius=0.0_rk
        ! An omitted mask builds the full disk. Sectors 1 to 8 each span 45 degrees counterclockwise from +X.
        integer,allocatable :: sectors(:)
    end type radial_volume_station

    real(rk), parameter :: quadratic(6)=[0.0_rk,0.0_rk,0.0_rk,1.0_rk,1.0_rk,1.0_rk]
    real(rk), parameter :: linear(4)=[0.0_rk,0.0_rk,1.0_rk,1.0_rk]
    real(rk), parameter :: half_diagonal=sqrt(0.5_rk)
    real(rk), parameter :: square_scale=half_diagonal*0.5_rk
    real(rk), parameter :: arc_weight=sqrt(0.5_rk*(1.0_rk+half_diagonal))
    ! The 45 degree sectors start at +X and progress counterclockwise.
    real(rk), parameter :: direction(2,8)=reshape([1.0_rk,0.0_rk, half_diagonal,half_diagonal, &
        0.0_rk,1.0_rk, -half_diagonal,half_diagonal, -1.0_rk,0.0_rk, &
        -half_diagonal,-half_diagonal, 0.0_rk,-1.0_rk, half_diagonal,-half_diagonal],[2,8])
    real(rk), parameter :: square(2,8)=square_scale*reshape([1.0_rk,0.0_rk, 1.0_rk,1.0_rk, &
        0.0_rk,1.0_rk, -1.0_rk,1.0_rk, -1.0_rk,0.0_rk, -1.0_rk,-1.0_rk, 0.0_rk,-1.0_rk, 1.0_rk,-1.0_rk],[2,8])



    !===============================================================================
    !> Ordered collection of connected trivariate NURBS patches.
    !!
    !! Valid side labels are `u_min/u_max`, `v_min/v_max`, and `w_min/w_max`,
    !! including the short aliases accepted by `connect`. The patch-B face map
    !! can reverse orientation, swap its two tangential axes, and flip either
    !! mapped axis. `continuity=-1` stores topology without constraints.
    !!
    !! Sampling is independent of the IGA knot discretization. The legacy
    !! `res1/res2/res3` form broadcasts three counts. A rank-one `res` contains
    !! common directional counts, while rank-two `res(d,k)` specifies direction
    !! `d` of patch `k`. `create(target_size=h)` estimates counts in physical
    !! space. New resolution overloads synchronize connected face-tangential
    !! directions by default, including axis swaps; `synchronize=.false.`
    !! retains exact independent requests.
    !!
    !! Invalid patch state uses 205. Connection, split and sensitivity diagnostics use
    !! the multipatch category. Sampling and export preserve the originating failure.
    type nurbs_multipatch_volume
        type(nurbs_volume), allocatable, private :: patches(:) !! Owned patch copies with spare append capacity.
        type(multipatch_connection), allocatable, private :: connections(:) !! Validated interface metadata.
        integer, private :: npatch = 0 !! Number of active patches.
        integer, private :: nconnection = 0 !! Number of active connections.

        type(debug) :: err !! Recoverable diagnostic state for the most recent failed operation.
    contains
        procedure :: extend_face,prepare_face_extension
        procedure :: split_member,split_member_copy
        procedure :: add_patch => add_patch_volume !!> Append a validated patch copy and optionally return its identifier.
        procedure :: connect => connect_volume !!> Validate metadata and trace-space shape, then record a face interface.
        procedure, private :: create_common => create_volume
        procedure, private :: create_uniform => create_volume_uniform
        procedure, private :: create_patches => create_volume_patches
        procedure :: resolve_mesh_cells => mesh_cells
        procedure :: target_samples !!> Directional sample requests before interface synchronization.
        procedure, private :: create_automatic => create_volume_automatic
        generic :: create => create_common, create_uniform, create_patches, create_automatic
            !!> Sample patches with common, patch-specific, or physically scaled resolutions.
        procedure :: finalize => clear_volume !!> Release patches and connections and reset counts.
        procedure :: get_conforming_mesh !!> Return sampled nodes and hexes with common interface IDs.
        procedure :: get_npatch => get_npatch_volume !!> Return the active patch count.
        procedure :: get_nconnection => get_nconnection_volume !!> Return the active connection count.
        procedure :: get_patch => get_patch_volume !!> Return a copy of one patch.
        procedure :: get_connection => get_connection_volume !!> Return a copy of one connection.
        procedure, private :: check_stored, check_candidate
        generic :: check_connection => check_stored, check_candidate !!> Check a stored index or a proposed connection in isolation.
        procedure :: check_interfaces !!> Check all or selected connections in assembly coordinates.
        procedure :: is_valid => is_valid_volume !!> Validate patch states, face maps, traces, and continuity.
        procedure :: is_rational => is_rational_volume !!> Report whether any patch has nonuniform rational weights.
        procedure :: cmp_dof_offsets => cmp_dof_offsets_volume !!> Return prefix offsets for unmerged patch controls.
        procedure :: assemble_sensitivities => assemble_sensitivities_volume !!> Assemble independent control and log-weight gradients.
        procedure :: cmp_dof_map => cmp_dof_map_volume !!> Compact directly shareable \(C^0\) controls.
        procedure :: interface_quadrature => interface_quadrature_volume !!> Paired integration on a connected boundary.
        procedure :: cmp_dof_constraint => cmp_dof_constraint_volume !!> Assemble derivative-continuity equations in CSR form.
        procedure :: cmp_elem => cmp_elem_volume !!> Concatenate patch element connectivity with optional shared numbering.
        procedure :: get_elem => cmp_elem_volume !!> Alias for [[nurbs_multipatch_volume:cmp_elem]].
        procedure :: cmp_elem_patch => cmp_elem_patch_volume !!> Return the owning patch identifier for every global element.
        procedure :: cmp_elem_local => cmp_elem_local_volume !!> Return the patch-local identifier for every global element.
        procedure :: export_Xc => export_Xc_volume !!> Export separate or combined patch control lattices.
        procedure :: export_Xg => export_Xg_volume !!> Export separate or combined cached patch geometry.
        procedure :: export_Xth_in_Xg => export_Xth_in_Xg_volume !!> Export separate or combined embedded parameter grids.
        procedure :: transform => transform_volume !!> Apply one affine map to every patch and cache.
        procedure :: rotate_Xc => rotate_Xc_volume !!> Rotate all patch control points.
        procedure :: rotate_Xg => rotate_Xg_volume !!> Rotate all cached patch geometry points.
        procedure :: translate_Xc => translate_Xc_volume !!> Translate all patch control points.
        procedure :: translate_Xg => translate_Xg_volume !!> Translate all cached patch geometry points.
    end type
    !===============================================================================

contains

    !> Size a grid against the active connections without copying patch or trace data.
    pure subroutine mesh_cells(this,requested,resolved,err,synchronize,conflicts,total,requested_total,synchronized,conforming)
        class(nurbs_multipatch_volume), intent(in) :: this
        integer, intent(in) :: requested(:,:)
        integer, allocatable, intent(out) :: resolved(:,:)
        type(debug), intent(out) :: err
        logical, optional, intent(in) :: synchronize,conforming
        type(mesh_axis_conflict), optional, allocatable, intent(out) :: conflicts(:)
        integer, optional, intent(out) :: total,requested_total
        integer, optional, allocatable, intent(out) :: synchronized(:,:)

        if(.not.this%err%ok)then
            err=this%err
            return
        end if
        call resolve_mesh_cells(3,this%npatch,this%connections,this%nconnection,requested,resolved,err, &
            synchronize,conflicts,total,requested_total,synchronized,conforming)
    end subroutine

    !> Assemble nonoverlapping axis-aligned blocks, subdividing partial contacts
    !! into matching whole faces. lower and upper have shape (3, number of blocks).
    !! Bounds are measured along the optional frame axes. The default frame is World.
    !! source_ids optionally identifies the input block for each output patch.
    subroutine build_block_volume(lower,upper,volume,source_ids,message,frame)
        type(coordinate_frame), optional, intent(in) :: frame
        real(rk), intent(in) :: lower(:,:),upper(:,:)
        type(nurbs_multipatch_volume), intent(out) :: volume
        integer, optional, allocatable, intent(out) :: source_ids(:)
        character(:), optional, allocatable, intent(out) :: message
        type(indexed_box), allocatable :: bounds(:),cells(:)
        type(multipatch_connection) :: connection
        real(rk), allocatable :: cuts(:,:)
        integer, allocatable :: contacts(:,:),parent(:),component(:),source_count(:),owners(:)
        logical, allocatable :: block_cuts(:,:,:)
        integer :: nblocks,i,j,axis,ncuts(3),span(3),counts(3),side_a,side_b,n,part,stat
        integer(int64) :: count_for_block
        real(rk) :: corner(3),opposite(3)

        if (present(message)) message=''
        if(present(frame))then
            if(.not.frame%valid())then
                call invalid_frame(volume%err,"build_block_volume")
                call reject_volume_build(volume,message)
                return
            end if
        end if
        nblocks=size(lower,2)
        if (size(lower,1)/=3.or.any(shape(upper)/=shape(lower)).or.nblocks==0) then
            call volume%err%set(code=1450,category="multipatch",location="build_block_volume",severity=debug_error, &
                message="The layout requires a lower and upper 3D corner for each block.", &
                suggestion="Supply matching 3 by N arrays with at least one block.")
            call reject_volume_build(volume,message)
            return
        end if
        if (.not.all(ieee_is_finite(lower)).or..not.all(ieee_is_finite(upper))) then
            call volume%err%set(code=1451,category="multipatch",location="build_block_volume",severity=debug_error, &
                message="Block coordinates must be finite.", &
                suggestion="Replace nonfinite coordinates before building the layout.")
            call reject_volume_build(volume,message)
            return
        end if
        if (any(upper<=lower)) then
            call volume%err%set(code=1452,category="multipatch",location="build_block_volume",severity=debug_error, &
                message="A block has a zero or negative extent.", &
                suggestion="Increase the upper bound above the lower bound on each axis.")
            call reject_volume_build(volume,message)
            return
        end if
        if (2_int64*nblocks>huge(nblocks)) then
            call layout_limit(volume,"build_block_volume",message)
            return
        end if
        allocate(bounds(nblocks),stat=stat)
        if (stat==0) allocate(cuts(2*nblocks,3),stat=stat)
        if (stat==0) allocate(contacts(nblocks,nblocks),stat=stat)
        if (stat==0) allocate(parent(nblocks),stat=stat)
        if (stat==0) allocate(source_count(nblocks),stat=stat)
        if (stat==0) allocate(block_cuts(2*nblocks,3,nblocks),stat=stat)
        if (stat/=0) then
            call layout_allocation_failed(volume,"build_block_volume",message)
            return
        end if
        parent=[(i,i=1,nblocks)]
        block_cuts=.false.
        do axis=1,3
            call unique_axis_cuts([lower(axis,:),upper(axis,:)],cuts(:,axis),ncuts(axis))
            do i=1,nblocks
                bounds(i)%lower(axis)=findloc(cuts(:ncuts(axis),axis),lower(axis,i),dim=1)
                bounds(i)%upper(axis)=findloc(cuts(:ncuts(axis),axis),upper(axis,i),dim=1)
                block_cuts(bounds(i)%lower(axis),axis,i)=.true.
                block_cuts(bounds(i)%upper(axis),axis,i)=.true.
            end do
        end do
        contacts=0
        do j=2,nblocks
            do i=1,j-1
                span=min(bounds(i)%upper,bounds(j)%upper)-max(bounds(i)%lower,bounds(j)%lower)
                if (all(span>0)) then
                    call volume%err%set(code=1455,category="multipatch",location="build_block_volume",severity=debug_error, &
                        message="The interiors of two volume blocks overlap.", &
                        suggestion="Move the blocks so that only their boundaries touch.")
                    call reject_volume_build(volume,message)
                    return
                end if
                contacts(i,j)=contact_axis(span)
                if (contacts(i,j)/=0) call disjoint_set_union(parent,i,j)
            end do
        end do
        call disjoint_set_map(parent,component)
        if (any(component/=component(1))) then
            call volume%err%set(code=1456,category="multipatch",location="build_block_volume",severity=debug_error, &
                message="The block layout is disconnected.", &
                suggestion="Join the blocks through faces with shared area.")
            call reject_volume_build(volume,message)
            return
        end if
        call align_face_cuts(bounds,contacts,block_cuts)
        n=0
        do i=1,nblocks
            counts=count(block_cuts(:,:,i),dim=1)-1
            count_for_block=1
            do axis=1,3
                count_for_block=count_for_block*counts(axis)
                if (count_for_block>huge(n)) then
                    call layout_limit(volume,"build_block_volume",message)
                    return
                end if
            end do
            if (3_int64*(int(n,int64)+count_for_block)>huge(n)) then
                call layout_limit(volume,"build_block_volume",message)
                return
            end if
            source_count(i)=int(count_for_block)
            n=n+source_count(i)
        end do
        allocate(cells(n),stat=stat)
        if (stat==0) allocate(volume%patches(n),stat=stat)
        if (stat==0.and.present(source_ids)) allocate(owners(n),stat=stat)
        if (stat/=0) then
            call layout_allocation_failed(volume,"build_block_volume",message)
            return
        end if
        volume%npatch=n
        part=0
        do i=1,nblocks
            call split_block(block_cuts(:,:,i),cells(part+1:part+source_count(i)))
            if (present(source_ids)) owners(part+1:part+source_count(i))=i
            part=part+source_count(i)
        end do
        do j=1,n
            do axis=1,3
                corner(axis)=cuts(cells(j)%lower(axis),axis)
                opposite(axis)=cuts(cells(j)%upper(axis),axis)
            end do
            call volume%patches(j)%set_hexahedron(opposite-corner,[2,2,2])
            call volume%patches(j)%translate_Xc(corner)
            if (.not.positive_volume(volume%patches(j))) then
                call reject_degenerate_patch(volume,j,"build_block_volume",message)
                return
            end if
        end do
        do j=2,n
            do i=1,j-1
                span=min(cells(i)%upper,cells(j)%upper)-max(cells(i)%lower,cells(j)%lower)
                axis=contact_axis(span)
                if (axis==0) cycle
                if (any((cells(i)%lower/=cells(j)%lower.or.cells(i)%upper/=cells(j)%upper).and.span>0)) then
                    call volume%err%set(code=1458,category="multipatch",location="build_block_volume",severity=debug_error, &
                        message="The block faces do not match after subdivision.", &
                        suggestion="Align the contacting faces or divide the layout into smaller blocks.")
                    call reject_volume_build(volume,message)
                    return
                end if
                side_a=2*axis-1
                if (cells(i)%upper(axis)==cells(j)%lower(axis)) side_a=2*axis
                side_b=opposite_side(side_a)
                call connection%set(i,side_a,j,side_b,0)
                call record_connection(volume%patches,n,3,volume%connections,volume%nconnection,connection,volume%err)
                if (.not.volume%err%ok) then
                    call reject_volume_build(volume,message)
                    return
                end if
            end do
        end do
        call finish_volume_build(volume,frame,message)
        if (.not.volume%err%ok) return
        if (present(source_ids)) call move_alloc(owners,source_ids)
    end subroutine build_block_volume

    subroutine finish_volume_build(volume,frame,message)
        type(nurbs_multipatch_volume),intent(inout) :: volume
        type(coordinate_frame),optional,intent(in) :: frame
        character(:),optional,allocatable,intent(inout) :: message
        type(debug) :: issue

        if(present(frame))call volume%transform(frame%axes,frame%origin)
        call volume%check_interfaces(issue)
        if (issue%ok) return
        volume%err=issue
        call reject_volume_build(volume,message)
    end subroutine

    subroutine reject_volume_build(volume,message)
        type(nurbs_multipatch_volume), intent(inout) :: volume
        character(:), optional, allocatable, intent(out) :: message

        call volume%finalize()
        if (present(message)) message=trim(volume%err%get_message())
    end subroutine reject_volume_build

    subroutine layout_limit(volume,location,message)
        type(nurbs_multipatch_volume),intent(inout) :: volume
        character(*),intent(in) :: location
        character(:),optional,allocatable,intent(out) :: message

        call volume%err%set(code=1453,category="multipatch",location=location,severity=debug_error, &
            message="The patch or interface count exceeds the supported integer range.", &
            suggestion="Use fewer subdivisions or split the layout into smaller assemblies.")
        call reject_volume_build(volume,message)
    end subroutine

    subroutine layout_allocation_failed(volume,location,message)
        type(nurbs_multipatch_volume),intent(inout) :: volume
        character(*),intent(in) :: location
        character(:),optional,allocatable,intent(out) :: message

        call volume%err%set(code=1454,category="multipatch",location=location,severity=debug_error, &
            message="There is insufficient memory to build the volume layout.", &
            suggestion="Reduce the layout size or free memory before retrying.")
        call reject_volume_build(volume,message)
    end subroutine

    subroutine reject_degenerate_patch(volume,id,location,message)
        type(nurbs_multipatch_volume),intent(inout) :: volume
        integer,intent(in) :: id
        character(*),intent(in) :: location
        character(:),optional,allocatable,intent(out) :: message

        volume%err=volume%patches(id)%err
        if (volume%err%ok) call volume%err%set(code=1457,category="multipatch",location=location,severity=debug_error, &
            message="The layout produced a degenerate volume patch.", &
            suggestion="Increase the separation between consecutive levels or block boundaries.")
        call reject_volume_build(volume,message)
    end subroutine

    subroutine unique_axis_cuts(input,cuts,count)
        real(rk), intent(in) :: input(:)
        real(rk), intent(out) :: cuts(:)
        integer, intent(out) :: count
        real(rk) :: sorted(size(input)), value
        integer :: i,j

        sorted=input
        do i=2,size(sorted)
            value=sorted(i); j=i-1
            do while(j>=1)
                if(sorted(j)<=value)exit
                sorted(j+1)=sorted(j)
                j=j-1
            end do
            sorted(j+1)=value
        end do
        count=1; cuts(1)=sorted(1)
        do i=2,size(sorted)
            if(sorted(i)==cuts(count))cycle
            count=count+1
            cuts(count)=sorted(i)
        end do
    end subroutine unique_axis_cuts

    integer function contact_axis(span) result(axis)
        integer, intent(in) :: span(3)

        axis=0
        if(count(span>0)==2.and.count(span==0)==1)axis=findloc(span,0,dim=1)
    end function contact_axis

    subroutine align_face_cuts(bounds,contacts,block_cuts)
        type(indexed_box), intent(in) :: bounds(:)
        integer, intent(in) :: contacts(:,:)
        logical, intent(inout) :: block_cuts(:,:,:)
        logical :: unchanged, keep
        integer :: a,b,axis,lo,hi,k

        do
            unchanged=.true.
            do b=2,size(bounds)
                do a=1,b-1
                    if(contacts(a,b)==0)cycle
                    do axis=1,3
                        if(axis==contacts(a,b))cycle
                        lo=max(bounds(a)%lower(axis),bounds(b)%lower(axis))
                        hi=min(bounds(a)%upper(axis),bounds(b)%upper(axis))
                        do k=lo,hi
                            keep=block_cuts(k,axis,a).or.block_cuts(k,axis,b)
                            if (block_cuts(k,axis,a).neqv.block_cuts(k,axis,b)) unchanged=.false.
                            block_cuts(k,axis,a)=keep
                            block_cuts(k,axis,b)=keep
                        end do
                    end do
                end do
            end do
            if(unchanged)exit
        end do
    end subroutine align_face_cuts

    subroutine split_block(block_cuts,cells)
        logical, intent(in) :: block_cuts(:,:)
        type(indexed_box), intent(out) :: cells(:)
        integer :: indices(size(block_cuts,1),3), sizes(3), axis, i,j,k, part

        do axis=1,3
            sizes(axis)=count(block_cuts(:,axis))
            indices(:sizes(axis),axis)=pack([(i,i=1,size(block_cuts,1))],block_cuts(:,axis))
        end do
        part=0
        do k=1,sizes(3)-1
            do j=1,sizes(2)-1
                do i=1,sizes(1)-1
                    part=part+1
                    cells(part)%lower=[indices(i,1),indices(j,2),indices(k,3)]
                    cells(part)%upper=[indices(i+1,1),indices(j+1,2),indices(k+1,3)]
                end do
            end do
        end do
    end subroutine split_block

    !> Construct a face-connected circular solid about the optional frame's Z axis (World by default). Each span uses a
    !! quadratic axial profile and exact rational circular arcs. The optional
    !! patch_ids(section,span) maps four central blocks followed by eight sectors
    !! to assembly IDs, with a zero for each omitted block.
    subroutine build_radial_volume(levels,volume,patch_ids,message,frame)
        type(coordinate_frame), optional, intent(in) :: frame
        type(radial_volume_station), intent(in) :: levels(:)
        type(nurbs_multipatch_volume), intent(out) :: volume
        integer, optional, allocatable, intent(out) :: patch_ids(:,:)
        character(:), optional, allocatable, intent(out) :: message
        integer, parameter :: section_count=radial_core_count+radial_sector_count
        integer, parameter :: core_neighbour(8)=[4,4,3,3,1,1,2,2]
        integer, parameter :: core_face(8)=[2,4,4,1,1,3,3,2]
        logical, parameter :: core_reversed(8)=[.false.,.true.,.true.,.true.,.true.,.false.,.false.,.false.]
        integer, allocatable :: slot(:,:),parent(:),component(:)
        integer :: layers,level,sector,next,id,i,part,stat
        real(rk) :: z(3),radius(3)

        if (present(message)) message=''
        if(present(frame))then
            if(.not.frame%valid())then
                call invalid_frame(volume%err,"build_radial_volume")
                call reject_volume_build(volume,message)
                return
            end if
        end if
        layers=size(levels)-1
        if (layers<1) then
            call volume%err%set(code=1459,category="multipatch",location="build_radial_volume",severity=debug_error, &
                message="The radial layout requires at least two axial levels.", &
                suggestion="Supply the start and end levels of the first span.")
            call reject_volume_build(volume,message)
            return
        end if
        if (.not.all(ieee_is_finite(levels%z)).or..not.all(ieee_is_finite(levels%radius)).or. &
            .not.all(ieee_is_finite(levels%control_radius))) then
            call volume%err%set(code=1460,category="multipatch",location="build_radial_volume",severity=debug_error, &
                message="An axial coordinate or radius is nonfinite.", &
                suggestion="Use finite axial coordinates, radii and control radii.")
            call reject_volume_build(volume,message)
            return
        end if
        if (any(levels%radius<=0.0_rk).or.any(levels%control_radius<0.0_rk)) then
            call volume%err%set(code=1461,category="multipatch",location="build_radial_volume",severity=debug_error, &
                message="An axial radius is nonpositive or a control radius is negative.", &
                suggestion="Supply positive radii and nonnegative control radii.")
            call reject_volume_build(volume,message)
            return
        end if
        if (any(levels(2:)%z<=levels(:layers)%z)) then
            call volume%err%set(code=1462,category="multipatch",location="build_radial_volume",severity=debug_error, &
                message="Axial levels are out of sequence or coincide.", &
                suggestion="Order the levels by strictly increasing local Z.")
            call reject_volume_build(volume,message)
            return
        end if
        if (levels(1)%control_radius/=0.0_rk.or.allocated(levels(1)%sectors)) then
            call volume%err%set(code=1463,category="multipatch",location="build_radial_volume",severity=debug_error, &
                message="The first level has no preceding span.", &
                suggestion="Specify control radii and sectors only from the second level onward.")
            call reject_volume_build(volume,message)
            return
        end if

        allocate(slot(section_count,layers),source=0,stat=stat)
        if (stat/=0) then
            call layout_allocation_failed(volume,"build_radial_volume",message)
            return
        end if
        part=0
        do level=1,layers
            if (allocated(levels(level+1)%sectors)) then
                associate(selection=>levels(level+1)%sectors)
                    if (size(selection)==0.or.any(selection<1).or.any(selection>radial_sector_count)) then
                        call volume%err%set(code=1464,category="multipatch",location="build_radial_volume",severity=debug_error, &
                            message="A sector selection is empty or out of range.", &
                            suggestion="Choose one or more distinct sector indices from 1 to 8.")
                        call reject_volume_build(volume,message)
                        return
                    end if
                    do i=1,size(selection)
                        sector=radial_core_count+selection(i)
                        if (slot(sector,level)/=0) then
                            call volume%err%set(code=1465,category="multipatch",location="build_radial_volume",severity=debug_error, &
                                message="A sector is selected more than once in the same span.", &
                                suggestion="Remove duplicate indices from the sector selection.")
                            call reject_volume_build(volume,message)
                            return
                        end if
                        slot(sector,level)=1
                    end do
                end associate
            else
                slot(:,level)=1
            end if
            if (3_int64*(int(part,int64)+count(slot(:,level)>0))>huge(part)) then
                call layout_limit(volume,"build_radial_volume",message)
                return
            end if
            do i=1,section_count
                if (slot(i,level)==0) cycle
                part=part+1
                slot(i,level)=part
            end do
        end do

        allocate(volume%patches(part),stat=stat)
        if (stat==0) allocate(parent(part),stat=stat)
        if (stat/=0) then
            call layout_allocation_failed(volume,"build_radial_volume",message)
            return
        end if
        volume%npatch=part
        parent=[(i,i=1,part)]
        do level=1,layers
            z=[levels(level)%z,0.5_rk*levels(level)%z+0.5_rk*levels(level+1)%z,levels(level+1)%z]
            radius=[levels(level)%radius,levels(level+1)%control_radius,levels(level+1)%radius]
            if (radius(2)==0.0_rk) radius(2)=0.5_rk*radius(1)+0.5_rk*radius(3)
            do i=1,section_count
                id=slot(i,level)
                if (id==0) cycle
                if (i<=radial_core_count) then
                    call make_radial_core(i,z,radius,volume%patches(id))
                else
                    call make_radial_sector(i-radial_core_count,z,radius,volume%patches(id))
                end if
                if (.not.positive_volume(volume%patches(id))) then
                    call reject_degenerate_patch(volume,id,"build_radial_volume",message)
                    return
                end if
            end do
        end do
        do level=1,layers
            call join(slot(1,level),2,slot(2,level),1)
            call join(slot(3,level),2,slot(4,level),1)
            call join(slot(1,level),4,slot(3,level),3)
            call join(slot(2,level),4,slot(4,level),3)
            do sector=1,radial_sector_count
                id=slot(radial_core_count+sector,level)
                next=slot(radial_core_count+mod(sector,radial_sector_count)+1,level)
                call join(id,4,next,3)
                call join(slot(core_neighbour(sector),level),core_face(sector),id,1,core_reversed(sector))
            end do
            if (level==1) cycle
            do i=1,section_count
                call join(slot(i,level-1),6,slot(i,level),5)
            end do
        end do
        if (.not.volume%err%ok) then
            call reject_volume_build(volume,message)
            return
        end if
        call disjoint_set_map(parent,component)
        if (any(component/=component(1))) then
            call volume%err%set(code=1466,category="multipatch",location="build_radial_volume",severity=debug_error, &
                message="The selected spans and sectors are disconnected.", &
                suggestion="Connect the spans and sectors through matching whole faces.")
            call reject_volume_build(volume,message)
            return
        end if
        call finish_volume_build(volume,frame,message)
        if (.not.volume%err%ok) return
        if (present(patch_ids)) call move_alloc(slot,patch_ids)

    contains

        subroutine join(a,side_a,b,side_b,reverse)
            integer, intent(in) :: a,side_a,b,side_b
            logical, optional, intent(in) :: reverse
            logical :: flip(2)
            type(multipatch_connection) :: connection

            if (a==0.or.b==0.or..not.volume%err%ok) return
            flip=.false.
            if (present(reverse)) flip(1)=reverse
            call connection%set(a,side_a,b,side_b,0,flip=flip)
            call record_connection(volume%patches,part,3,volume%connections,volume%nconnection,connection,volume%err)
            call disjoint_set_union(parent,a,b)
        end subroutine join
    end subroutine build_radial_volume

    subroutine make_radial_core(core,z,radius,volume)
        integer,intent(in) :: core
        real(rk),intent(in) :: z(3),radius(3)
        type(nurbs_volume),intent(out) :: volume
        real(rk) :: x(3),y(3),points(27,3)
        integer :: u,v,w,row

        x=half_square(mod(core-1,2))
        y=half_square((core-1)/2)
        row=0
        do w=1,3
            do v=1,3
                do u=1,3
                    row=row+1
                    points(row,:)=[x(u)*radius(w),y(v)*radius(w),z(w)]
                end do
            end do
        end do
        call volume%set(knot1=quadratic,knot2=quadratic,knot3=quadratic,Xc=points, &
            Wc=spread(1.0_rk,1,size(points,1)),degree=[2,2,2])
    end subroutine make_radial_core

    pure function half_square(side) result(positions)
        integer,intent(in) :: side
        real(rk) :: positions(3)

        positions=square_scale*(real(side,rk)+[-1.0_rk,-0.5_rk,0.0_rk])
    end function half_square

    subroutine make_radial_sector(sector,z,radius,volume)
        integer,intent(in) :: sector
        real(rk),intent(in) :: z(3),radius(3)
        type(nurbs_volume),intent(out) :: volume
        real(rk) :: inside(2,3),outside(2,3),points(18,3),weights(18)
        integer :: next,v,w,row

        ! The outside uses the exact quadratic rational arc on a circle.
        ! Unit weights on the inner edge match the planar square core.
        next=mod(sector,radial_sector_count)+1
        inside(:,1)=square(:,sector)
        inside(:,3)=square(:,next)
        inside(:,2)=0.5_rk*(inside(:,1)+inside(:,3))
        outside(:,1)=direction(:,sector)
        outside(:,3)=direction(:,next)
        outside(:,2)=(outside(:,1)+outside(:,3))/(2.0_rk*arc_weight**2)
        weights=1.0_rk
        do w=1,3
            do v=1,3
                row=6*(w-1)+2*(v-1)+1
                points(row,:)=[radius(w)*inside(:,v),z(w)]
                points(row+1,:)=[radius(w)*outside(:,v),z(w)]
                if(v==2)weights(row+1)=arc_weight
            end do
        end do
        call volume%set(knot1=linear,knot2=quadratic,knot3=quadratic,Xc=points,Wc=weights,degree=[1,2,2])
    end subroutine make_radial_sector

    logical function positive_volume(volume) result(valid)
        type(nurbs_volume), intent(inout) :: volume
        real(rk) :: measure

        valid=.false.
        if(.not.volume%is_valid())return
        call volume%cmp_volume(measure,strict=.true.)
        valid=volume%err%ok.and.ieee_is_finite(measure).and.measure>0.0_rk
    end function positive_volume


    !> Split one member and propagate its cut across tangentially connected interfaces.
    !! Lower children retain their parent IDs. For each original member, upper_ids
    !! gives its new child and cut_axes gives its local split axis. Both are zero
    !! for members outside the propagated cut.
    pure subroutine split_member(this,member,axis,parameter,upper_ids,cut_axes)
        class(nurbs_multipatch_volume), intent(inout) :: this
        integer, intent(in) :: member,axis
        real(rk), intent(in) :: parameter
        integer, allocatable, optional, intent(out) :: upper_ids(:),cut_axes(:)
        type(nurbs_multipatch_volume) :: result
        call this%split_member_copy(member,axis,parameter,result,upper_ids,cut_axes)
        this%err=result%err
        if (.not.this%err%ok) return
        this%npatch=result%npatch
        this%nconnection=result%nconnection
        call move_alloc(result%patches,this%patches)
        call move_alloc(result%connections,this%connections)
    end subroutine split_member

    !> Prepare the complete split as a separate assembly without copying the input before subdivision.
    pure subroutine split_member_copy(this,member,axis,parameter,result,upper_ids,cut_axes)
        class(nurbs_multipatch_volume), intent(in) :: this
        type(nurbs_multipatch_volume), intent(out) :: result
        integer, intent(in) :: member,axis
        real(rk), intent(in) :: parameter
        integer, allocatable, optional, intent(out) :: upper_ids(:),cut_axes(:)
        type(nurbs_volume), allocatable :: parts(:)
        type(multipatch_connection), allocatable :: joins(:)
        integer, allocatable :: dirs(:),upper(:)
        real(rk), allocatable :: values(:)
        integer :: i,njoin

        result%err=this%err
        call plan_member_split(this%patches,this%npatch,this%connections,this%nconnection,3,member,axis,parameter, &
            dirs,values,upper,result%err)
        if (.not.result%err%ok) return
        allocate(parts(this%npatch+count(dirs/=0)))
        do i=1,this%npatch
            if (dirs(i)==0) cycle
            if (this%patches(i)%get_parameter_wrapping(dirs(i))) then
                call wrapped_split(result%err)
                return
            end if
            call this%patches(i)%split(dirs(i),values(i),parts(i),parts(upper(i)))
            result%err=parts(i)%err
            if (.not.result%err%ok) return
        end do
        do i=1,this%npatch
            if (dirs(i)==0) parts(i)=this%patches(i)
        end do
        call rebuild_split_interfaces(parts,3,this%connections,this%nconnection,dirs,upper,joins,njoin,result%err)
        if (.not.result%err%ok) return
        call check_assembly(parts,size(parts),joins,njoin,3,result%err)
        if (.not.result%err%ok) return
        result%npatch=size(parts)
        result%nconnection=njoin
        call move_alloc(parts,result%patches)
        call move_alloc(joins,result%connections)
        if (present(upper_ids)) call move_alloc(upper,upper_ids)
        if (present(cut_axes)) call move_alloc(dirs,cut_axes)
    end subroutine split_member_copy

    !> Extend an unoccupied face by a displacement directed out of the parent at its centre.
    !! Preserves the parent's handedness and records a C0 connection to the new W-min face.
    !! Extension diagnostics distinguish wrapped seams (1401), occupied faces (1402),
    !! missing members (1403), invalid face indices (1404), invalid displacements (1405),
    !! non-3D coordinates (1406), singular faces (1407) and inward or tangent directions (1408).
    !! Inspect `err` and reset it before retrying a failed edit.
    pure subroutine extend_face(this,member,side,vector,id)
        class(nurbs_multipatch_volume), intent(inout) :: this
        integer, intent(in) :: member,side
        real(rk), contiguous, intent(in) :: vector(:)
        integer, optional, intent(out) :: id
        type(nurbs_volume) :: solid
        type(multipatch_connection) :: join
        type(debug) :: status
        integer :: new_id

        if (present(id)) id=0
        call this%prepare_face_extension(member,side,vector,solid,join,status)
        this%err=status
        if (.not.this%err%ok) return
        call this%add_patch(solid,new_id)
        if (.not.this%err%ok) return
        call record_connection(this%patches,this%npatch,3,this%connections,this%nconnection,join,this%err)
        if (.not.this%err%ok) then
            call this%patches(new_id)%finalize()
            this%npatch=this%npatch-1
            return
        end if
        if (present(id)) id=new_id
    end subroutine extend_face

    !> Prepare only the extrusion and join without copying the complete assembly.
    pure subroutine prepare_face_extension(this,member,side,vector,solid,join,err)
        class(nurbs_multipatch_volume), intent(in) :: this
        integer, intent(in) :: member,side
        real(rk), contiguous, intent(in) :: vector(:)
        type(debug), intent(out) :: err
        type(nurbs_surface) :: face,oriented
        type(nurbs_volume), intent(out) :: solid
        type(multipatch_connection), intent(out) :: join
        real(rk), allocatable :: knot(:),derivative(:)
        real(rk) :: t(3),tangent(3,3),normal(3),offset,along,outward,magnitude
        integer :: i,j,d,axis,axes(3),order(3)
        logical :: flip_first

        err=this%err
        if (.not.err%ok) return
        if (member<1.or.member>this%npatch) then
            call err%set(code=1403,category="multipatch",location="extend_face", &
                message="The source volume is not a member of this assembly.", &
                suggestion="Select a volume in the target assembly.",severity=debug_error)
            return
        end if
        if (side<1.or.side>6) then
            call err%set(code=1404,category="multipatch",location="extend_face", &
                message="The volume face index is outside the range 1 to 6.", &
                suggestion="Select a face of the source volume.",severity=debug_error)
            return
        end if
        if (size(vector)/=3.or..not.all(ieee_is_finite(vector))) then
            call err%set(code=1405,category="multipatch",location="extend_face", &
                message="The displacement requires three finite components.", &
                suggestion="Supply finite X, Y and Z values.",severity=debug_error)
            return
        end if
        axis=(side+1)/2
        if (this%patches(member)%get_parameter_wrapping(axis)) then
            call err%set(code=1401,category="multipatch",location="extend_face", &
                message="A periodic seam cannot be extended.", &
                suggestion="Select an exterior face in an open direction.",severity=debug_error)
            return
        end if
        do i=1,this%nconnection
            associate(c=>this%connections(i))
                if ((c%get_patch_a()==member.and.c%get_side_a()==side).or.(c%get_patch_b()==member.and.c%get_side_b()==side)) then
                    call err%set(code=1402,category="multipatch",location="extend_face", &
                        message="The selected face already has a connection.", &
                        suggestion="Select an unconnected exterior face.",severity=debug_error)
                    return
                end if
            end associate
        end do
        axes=boundary_axes(side)
        associate(patch=>this%patches(member))
            do d=1,3
                knot=patch%get_knot(d)
                i=patch%get_degree(d)+1
                j=patch%get_nc(d)+1
                t(d)=0.5_rk*knot(i)+0.5_rk*knot(j)
                if (d==axis) t(d)=knot(merge(i,j,mod(side,2)==1))
            end do
            do d=1,3
                order=0
                order(axes(d))=1
                derivative=patch%cmp_Xg(t,order)
                if (size(derivative)/=3) then
                    call err%set(code=1406,category="multipatch",location="extend_face", &
                        message="The volume requires three physical coordinates.", &
                        suggestion="Select a three-dimensional volume.",severity=debug_error)
                    return
                end if
                tangent(:,d)=derivative
                magnitude=maxval(abs(derivative))
                if (magnitude>0.0_rk) tangent(:,d)=derivative/magnitude
            end do
            normal=tangent([2,3,1],1)*tangent([3,1,2],2)-tangent([3,1,2],1)*tangent([2,3,1],2)
            along=dot_product(normal,tangent(:,3))
            if (.not.ieee_is_finite(along).or.along==0.0_rk) then
                call err%set(code=1407,category="multipatch",location="extend_face", &
                    message="The volume has no regular outward direction at the face centre.", &
                    suggestion="Repair the volume or select another face.",severity=debug_error)
                return
            end if
            magnitude=maxval(abs(vector))
            offset=0.0_rk
            if (magnitude>0.0_rk) offset=dot_product(normal,vector/magnitude)
            outward=merge(-1.0_rk,1.0_rk,mod(side,2)==1)
            if (offset*sign(1.0_rk,along)*outward<=0.0_rk) then
                call err%set(code=1408,category="multipatch",location="extend_face", &
                    message="The displacement must point outside the volume at the face centre.", &
                    suggestion="Choose a nonzero direction pointing out of the selected face.",severity=debug_error)
                return
            end if
            face=patch%slice(axis,t(axis))
            if (face%err%has_error()) then
                err=face%err
                return
            end if
        end associate
        flip_first=any(side==[1,4,5])
        if (flip_first) then
            oriented=face%reverse(1)
            if (oriented%err%has_error()) then
                err=oriented%err
                return
            end if
            solid=extrude(oriented,vector)
        else
            solid=extrude(face,vector)
        end if
        err=solid%err
        if (.not.err%ok) return
        call join%set(member,side,this%npatch+1,5,0,flip=[flip_first,.false.])
    end subroutine prepare_face_extension

    !===============================================================================
    !> author: Seyed Ali Ghasemi
    !> license: BSD 3-Clause
    !> Append a copy of a valid volume patch.
    pure subroutine add_patch_volume(this, patch, id)
        class(nurbs_multipatch_volume), intent(inout) :: this
            !! Multipatch container.
        type(nurbs_volume), intent(in) :: patch
            !! Complete, internally consistent volume geometry with a clear diagnostic state.
        integer, intent(out), optional :: id
            !! Assigned one-based patch identifier; zero is returned on failure.
        type(nurbs_volume), allocatable :: tmp(:)

        call check_new_patch(3,patch,patch%err%ok,this%err,id)
        if (.not.this%err%ok) return
        if (.not. allocated(this%patches)) then
            allocate(this%patches(multipatch_growth_capacity(0)))
        else if (this%npatch == size(this%patches)) then
            allocate(tmp(multipatch_growth_capacity(this%npatch)))
            tmp(:this%npatch) = this%patches
            call move_alloc(tmp, this%patches)
        end if
        this%npatch = this%npatch + 1
        this%patches(this%npatch) = patch
        if (present(id)) id = this%npatch
    end subroutine
    !===============================================================================


    !===============================================================================
    !> author: Seyed Ali Ghasemi
    !> license: BSD 3-Clause
    !> Apply one common affine transformation to all volume patches.
    !!
    !! Every control lattice and existing sampled-geometry cache receives
    !! \(\widetilde{\mathbf x}=\mathbf c+\mathbf A(\mathbf x-\mathbf c)+
    !! \mathbf b\). A common affine map preserves matching interface jets and
    !! homogeneous projective relations, so recorded \(C^n\) and \(G^n\)
    !! connections remain valid whenever the original multipatch was valid.
    pure subroutine transform_volume(this, linear, translation, center, spatial, invertible)
        class(nurbs_multipatch_volume), intent(inout) :: this
        real(rk), intent(in), contiguous :: linear(:,:)
            !! Square linear map shared by every patch.
        real(rk), intent(in), contiguous, optional :: translation(:)
            !! Shared translation vector.
        real(rk), intent(in), contiguous, optional :: center(:)
            !! Shared transformation center.
        logical, optional, intent(in) :: spatial,invertible

        if (.not.this%err%ok.or.this%npatch<1) return
        call transform_volume_set(this%patches(:this%npatch),this%err,linear,translation,center,spatial,invertible=invertible)
    end subroutine
    !===============================================================================


    !===============================================================================
    !> author: Seyed Ali Ghasemi
    !> license: BSD 3-Clause
    !> Export one combined visualization dataset without merging patch points.
    !!
    !! Keeping each patch's points distinct preserves discontinuous point data
    !! and projective patch ownership. `patch_id` records the one-based owner
    !! of every output cell.
    impure subroutine export_combined_volume(this, filename, source, res, encoding)
        class(nurbs_multipatch_volume), intent(inout) :: this
        character(len=*), intent(in) :: filename
        character(len=*), intent(in) :: source
        integer, intent(in), optional :: res
        character(len=*), intent(in), optional :: encoding

        character(len=8), parameter :: cell_field_names(1) = ["patch_id"]
        real(rk), allocatable :: patch_points(:,:), points(:,:), cell_data(:,:)
        real(rk), allocatable :: knot1(:), knot2(:), knot3(:)
        integer, allocatable :: patch_elem(:,:), elemConn(:,:)
        integer :: cell,cell_offset,i,line,node,point_offset,vtk_cell_type
        integer :: ncell,ncoord,nnode,npoint,patch_npoint,span_count1,span_count2,span_count3

        if (.not.this%err%ok) return
        if (this%npatch==0) then
            call missing_data(this%err)
            return
        end if
        npoint = 0
        ncell = 0
        nnode = 0
        do i = 1, this%get_npatch()
            if (.not.this%patches(i)%err%ok) then
                this%err=this%patches(i)%err
                return
            end if
            select case (source)
            case ("Xc")
                patch_npoint = product(this%patches(i)%get_nc())
                ncoord = size(this%patches(i)%get_Xc(1))
                patch_elem = this%patches(i)%get_elem_Xc_vis()
                if (size(patch_elem) == 0) then
                    patch_elem = this%patches(i)%cmp_elem_Xc_vis()
                end if
            case ("Xg")
                patch_npoint = product(this%patches(i)%get_ng())
                if (patch_npoint<1) then
                    call missing_data(this%err)
                    return
                end if
                ncoord = size(this%patches(i)%get_Xg(1))
                patch_elem = this%patches(i)%get_elem_Xg_vis()
                if (size(patch_elem) == 0) then
                    patch_elem = this%patches(i)%cmp_elem_Xg_vis()
                end if
            case ("Xth")
                knot1 = this%patches(i)%get_knot(1)
                knot2 = this%patches(i)%get_knot(2)
                knot3 = this%patches(i)%get_knot(3)
                span_count1 = active_span_count(&
                    knot1,&
                    this%patches(i)%get_nc(1),&
                    this%patches(i)%get_degree(1))
                span_count2 = active_span_count(&
                    knot2,&
                    this%patches(i)%get_nc(2),&
                    this%patches(i)%get_degree(2))
                span_count3 = active_span_count(&
                    knot3,&
                    this%patches(i)%get_nc(3),&
                    this%patches(i)%get_degree(3))
                ncoord = size(this%patches(i)%get_Xc(1))
                call check_line_extent([span_count1,span_count2,span_count3],res,ncoord,npoint,nnode,ncell,this%err)
                if (.not.this%err%ok) return
                cycle
            case default
                call unsupported_export(this%err)
                return
            end select
            if (.not.allocated(patch_elem)) then
                call missing_data(this%err)
                return
            end if
            call check_export_extent(patch_npoint,size(patch_elem,2),size(patch_elem,1),ncoord,npoint,nnode,ncell,this%err)
            if (.not.this%err%ok) return
        end do

        if (source == "Xth") then
            nnode = 2
            vtk_cell_type = 3
        else
            vtk_cell_type = 12
        end if
        allocate(points(npoint,3), elemConn(ncell,nnode), cell_data(ncell,1))
        points = 0.0_rk
        point_offset = 0
        cell_offset = 0
        do i = 1, this%get_npatch()
            select case (source)
            case ("Xc")
                patch_points = this%patches(i)%get_Xc()
                patch_elem = this%patches(i)%get_elem_Xc_vis()
                if (size(patch_elem) == 0) patch_elem = this%patches(i)%cmp_elem_Xc_vis()
            case ("Xg")
                patch_points = this%patches(i)%get_Xg()
                patch_elem = this%patches(i)%get_elem_Xg_vis()
                if (size(patch_elem) == 0) patch_elem = this%patches(i)%cmp_elem_Xg_vis()
            case ("Xth")
                call this%patches(i)%cmp_Xth_in_Xg(&
                    Xg       = patch_points,&
                    elemConn = patch_elem,&
                    res      = res)
            case default
                return
            end select
            points(point_offset+1:point_offset+size(patch_points,1),1:size(patch_points,2)) = patch_points
            if (source == "Xth") then
                do line = 1, size(patch_elem,1)
                    do node = 1, size(patch_elem,2) - 1
                        cell_offset = cell_offset+1
                        elemConn(cell_offset,:) = [&
                            patch_elem(line,node)+point_offset,&
                            patch_elem(line,node+1)+point_offset]
                        cell_data(cell_offset,1) = real(i,rk)
                    end do
                end do
            else
                do cell = 1, size(patch_elem,1)
                    cell_offset = cell_offset+1
                    elemConn(cell_offset,:) = patch_elem(cell,:)+point_offset
                    cell_data(cell_offset,1) = real(i,rk)
                end do
            end if
            point_offset = point_offset+size(patch_points,1)
        end do
        if (point_offset /= npoint .or. cell_offset /= ncell) then
            call export_size_error(this%err)
            return
        end if

        call export_vtk_legacy(&
            filename         = filename,&
            points           = points,&
            elemConn         = elemConn,&
            vtkCellType      = vtk_cell_type,&
            encoding         = encoding,&
            cell_data        = cell_data,&
            cell_field_names = cell_field_names, &
            err              = this%err)
    end subroutine export_combined_volume
    !===============================================================================


    !===============================================================================
    !> author: Seyed Ali Ghasemi
    !> license: BSD 3-Clause
    !> Record two volume faces with parametric \(C^n\) or geometric metadata.
    !! `geometric` defaults to `.false.` for C^n continuity.
    !! For the compact G^n representation, `reparameterization` stores the
    !! scalar normal transition derivatives. The general representation uses
    !! `transition_jet(i,j,c,r)`, the tensor-product Bernstein coefficient
    !! `(i,j)` of \(\partial_{\eta_A}^r\Phi_c(\tau_1,\tau_2,0)\).
    !! Components `c=1:2` follow the two mapped patch-B tangential directions
    !! after orientation and `c=3` is the patch-B normal coordinate.
    !! `projective_jet(i,j,r+1)` stores the corresponding homogeneous
    !! projective-factor derivatives. Do not pass both compact and full
    !! transition jets.
    !!
    !! The mapped tangential degrees must match. At order zero with an implicit
    !! weight scale, interpolating normal endpoints also accept a whole clamped
    !! face refined by knot insertion in either or both tangential directions.
    !! Call `is_valid` to verify physical geometry and denominator compatibility.
    !!
    pure subroutine connect_volume(this, patch_a, side_a, patch_b, side_b, continuity, reverse, swap, flip, &
        geometric, reparameterization, transition_jet, projective_jet)
        class(nurbs_multipatch_volume), intent(inout) :: this
            !! Multipatch container.
        integer, intent(in) :: patch_a
            !! One-based first patch identifier.
        integer, intent(in) :: patch_b
            !! One-based second patch identifier.
        character(len=*), intent(in) :: side_a
            !! First face label (`u_min` through `w_max`).
        character(len=*), intent(in) :: side_b
            !! Second face label.
        integer, intent(in), optional :: continuity
            !! Requested order, default zero; `-1` disables constraints.
        logical, intent(in), optional :: reverse
            !! Reverse both mapped tangential orientations.
        logical, intent(in), optional :: swap
            !! Exchange patch-B tangential axes before matching.
        logical, intent(in), optional :: geometric
            !! Select geometric rather than parametric continuity.
        logical, intent(in), optional, contiguous :: flip(:)
            !! Reverse either mapped patch-B tangential axis.
        real(rk), intent(in), contiguous, optional :: reparameterization(:)
            !! Compact normalized normal transition derivatives for \(G^n\).
        real(rk), intent(in), contiguous, optional :: transition_jet(:,:,:,:)
            !! Full Bernstein transition coefficients `[q1+1,q2+1,3,n]`.
        real(rk), intent(in), contiguous, optional :: projective_jet(:,:,:)
            !! Bernstein projective-factor coefficients `[q1+1,q2+1,n+1]`.
        type(multipatch_connection) :: conn
        integer :: side_a_id, side_b_id, continuity_

        call resolve_patch_interface(this%patches,this%npatch,3,patch_a,side_a,patch_b,side_b,continuity, &
            side_a_id,side_b_id,continuity_,this%err)
        if (.not.this%err%ok) return
        call conn%set(patch_a, side_a_id, patch_b, side_b_id, continuity_, reverse, geometric=geometric, &
            swap=swap, flip=flip, reparameterization=reparameterization, &
            transition_jet=transition_jet, projective_jet=projective_jet)
        call record_connection(this%patches,this%npatch,3,this%connections,this%nconnection,conn,this%err)
    end subroutine
    !===============================================================================


    !===============================================================================
    !> author: Seyed Ali Ghasemi
    !> license: BSD 3-Clause
    !> Release all owned volume patches and connections.
    !!
    !! Active counts are reset to zero and the multipatch diagnostic is
    !! preserved.
    pure elemental subroutine clear_volume(this)
        class(nurbs_multipatch_volume), intent(inout) :: this

        if (allocated(this%patches)) deallocate(this%patches)
        if (allocated(this%connections)) deallocate(this%connections)
        this%npatch = 0
        this%nconnection = 0
    end subroutine
    !===============================================================================


    !===============================================================================
    !> author: Seyed Ali Ghasemi
    !> license: BSD 3-Clause
    !> Return the number of active volume patches.
    pure elemental integer function get_npatch_volume(this) result(n)
        class(nurbs_multipatch_volume), intent(in) :: this

        n = this%npatch
    end function
    !===============================================================================


    !===============================================================================
    !> author: Seyed Ali Ghasemi
    !> license: BSD 3-Clause
    !> Return the number of recorded face connections.
    pure elemental integer function get_nconnection_volume(this) result(n)
        class(nurbs_multipatch_volume), intent(in) :: this

        n = this%nconnection
    end function
    !===============================================================================


    !===============================================================================
    !> author: Seyed Ali Ghasemi
    !> license: BSD 3-Clause
    !> Return a value copy of patch `i`.
    !!
    !! An out-of-range one-based identifier returns a default empty patch.
    pure function get_patch_volume(this, i) result(patch)
        class(nurbs_multipatch_volume), intent(in) :: this
        integer, intent(in) :: i
        type(nurbs_volume) :: patch

        if (i < 1 .or. i > this%npatch) return
        patch = this%patches(i)
    end function
    !===============================================================================


    !===============================================================================
    !> author: Seyed Ali Ghasemi
    !> license: BSD 3-Clause
    !> Return a value copy of connection `i`.
    !!
    !! An out-of-range one-based identifier returns a default connection.
    pure function get_connection_volume(this, i) result(conn)
        class(nurbs_multipatch_volume), intent(in) :: this
        integer, intent(in) :: i
        type(multipatch_connection) :: conn

        if (i < 1 .or. i > this%nconnection) return
        conn = this%connections(i)
    end function
    !===============================================================================


    !===============================================================================
    !> author: Seyed Ali Ghasemi
    !> license: BSD 3-Clause
    !> Return prefix offsets into patch-concatenated control-variable numbering.
    !! The result starts at zero and its final entry is the total unmerged
    !! control-point count across all volume patches.
    pure function cmp_dof_offsets_volume(this) result(offsets)
        class(nurbs_multipatch_volume), intent(in) :: this
        integer, allocatable :: offsets(:)
        offsets = multipatch_dof_offsets(this%patches,this%npatch)
    end function
    !===============================================================================


    !===============================================================================
    !> author: Seyed Ali Ghasemi
    !> license: BSD 3-Clause
    !> Number scalar controls across periodic seams and directly shareable faces.
    !! The input index follows patch storage order. A directly shared trace requires
    !! an interpolatory endpoint on each side and proportional oriented trace weights.
    !! Call `is_valid` to check the geometry. General traces use
    !! [[nurbs_multipatch_volume:cmp_dof_constraint]].
    pure function cmp_dof_map_volume(this, active_only) result(map)
        class(nurbs_multipatch_volume), intent(in) :: this
        logical, optional, intent(in) :: active_only
            !! Number participating controls in first-active storage order and return zero elsewhere.
        integer, allocatable :: map(:)

        call multipatch_dof_map(this%patches,this%connections,this%nconnection,this%cmp_dof_offsets(),active_only,map)
    end function

    !> Quadrature on both trace meshes. See `interface_quadrature`.
    pure subroutine interface_quadrature_volume(this,connection,Xt_a,Xt_b,weight,ngauss,physical,err)
        class(nurbs_multipatch_volume), intent(in) :: this
        integer, intent(in) :: connection
        real(rk), allocatable, intent(out) :: Xt_a(:,:),Xt_b(:,:),weight(:)
        integer, optional, intent(in) :: ngauss(:)
        logical, optional, intent(in) :: physical
        type(debug), optional, intent(out) :: err
        call interface_quadrature(this%patches,this%npatch,this%connections,this%nconnection,3,this%err, &
            connection,Xt_a,Xt_b,weight,ngauss,physical,err)
    end subroutine

    !> Assemble patch-local partials in independent design variables. See `assemble_design_gradient`.
    pure subroutine assemble_sensitivities_volume(this,local_dXc,local_dlogWc,dXc,dlogWc,err,map)
        class(nurbs_multipatch_volume), intent(in) :: this
        real(rk), optional, intent(in) :: local_dXc(:,:),local_dlogWc(:)
        real(rk), optional, allocatable, intent(out) :: dXc(:,:),dlogWc(:)
        type(debug), optional, intent(out) :: err
        integer, optional, allocatable, intent(out) :: map(:)
        type(debug) :: status
        call this%check_interfaces(status)
        call assemble_design_gradient(this%patches,this%connections,this%nconnection,this%cmp_dof_offsets(), &
            status%ok,local_dXc,local_dlogWc,dXc,dlogWc,err,map,validation=status)
    end subroutine
    !===============================================================================


    !===============================================================================
    !> author: Seyed Ali Ghasemi
    !> license: BSD 3-Clause
    !> Assemble one-based sparse continuity equations for connected faces.
    !! Call `is_valid` to verify the geometry. See `constraint_rows`
    !! for the field, solver-numbering and connection-filter options.
    pure subroutine cmp_dof_constraint_volume(this, rowptr, col, val, geometric, field, err, active_only)
        class(nurbs_multipatch_volume), intent(in) :: this
        integer, allocatable, intent(out) :: rowptr(:),col(:)
        real(rk), allocatable, intent(out) :: val(:)
        logical, optional, intent(in) :: geometric,field,active_only
        type(debug), optional, intent(out) :: err
        call constraint_rows(this%patches,this%connections,this%nconnection,this%cmp_dof_offsets(), &
            rowptr,col,val,geometric,field,err,active_only=active_only)
    end subroutine

    !===============================================================================


    !===============================================================================
    !> author: Seyed Ali Ghasemi
    !> license: BSD 3-Clause
    !> Concatenate active tensor-product elements from all volume patches.
    !! Rows follow patch insertion order and direction-1-fastest local element
    !! order. Different local basis sizes are zero-padded to the largest row.
    !! `shared=.true.` applies direct sharing from the compact map; the default
    !! retains unmerged patch-offset numbering. General unclamped traces and
    !! rational traces with nonconstant projective scale still require
    !! `cmp_dof_constraint`.
    pure function cmp_elem_volume(this, shared, active_only) result(elem)
        class(nurbs_multipatch_volume), intent(in) :: this
        logical, intent(in), optional :: shared
        logical, intent(in), optional :: active_only
            !! Use the shared active solver IDs, with zero padding for shorter element rows.
        integer, allocatable :: elem(:,:), map(:)

        if (requested(shared) .or. requested(active_only)) map=this%cmp_dof_map(active_only)
        call multipatch_elements(this%patches,this%cmp_dof_offsets(),elem,map)
    end function
    !===============================================================================


    !===============================================================================
    !> author: Seyed Ali Ghasemi
    !> license: BSD 3-Clause
    !> Return the owning patch identifier for every concatenated element.
    !!
    !! Result ordering is identical to [[nurbs_multipatch_volume:cmp_elem]].
    pure function cmp_elem_patch_volume(this) result(patch_id)
        class(nurbs_multipatch_volume), intent(in) :: this
        integer, allocatable :: patch_id(:)
        integer, allocatable :: rows(:)

        call element_layout(this%patches, this%get_npatch(), rows)
        call multipatch_element_ids(rows, local=.false., ids=patch_id)
    end function
    !===============================================================================


    !===============================================================================
    !> author: Seyed Ali Ghasemi
    !> license: BSD 3-Clause
    !> Return each concatenated element's one-based patch-local identifier.
    !!
    !! Result ordering is identical to [[nurbs_multipatch_volume:cmp_elem]].
    pure function cmp_elem_local_volume(this) result(local_id)
        class(nurbs_multipatch_volume), intent(in) :: this
        integer, allocatable :: local_id(:)
        integer, allocatable :: rows(:)

        call element_layout(this%patches, this%get_npatch(), rows)
        call multipatch_element_ids(rows, local=.true., ids=local_id)
    end function

    !===============================================================================


    !> Check a single connection independently of other interfaces.
    pure subroutine check_stored(this,index,err,rtol,atol)
        class(nurbs_multipatch_volume), intent(in) :: this
        integer, intent(in) :: index
        type(debug), intent(out) :: err
        real(rk), optional, intent(in) :: rtol,atol
        call check_stored_connection(this%patches,this%npatch,this%connections,this%nconnection,3,index,err,rtol,atol)
    end subroutine

    !> Test a proposed mapping without adding it to the assembly.
    pure subroutine check_candidate(this,candidate,err,rtol,atol)
        class(nurbs_multipatch_volume), intent(in) :: this
        type(multipatch_connection), intent(in) :: candidate
        type(debug), intent(out) :: err
        real(rk), optional, intent(in) :: rtol,atol
        call check_candidate_connection(this%patches,this%npatch,3,candidate,err,rtol,atol)
    end subroutine

    !> Check the specified rows against the same physical origin and tolerances as is_valid.
    pure subroutine check_interfaces(this,err,selected,rtol,atol)
        class(nurbs_multipatch_volume), intent(in) :: this
        type(debug), intent(out) :: err
        integer, optional, intent(in) :: selected(:)
        real(rk), optional, intent(in) :: rtol,atol
        if (.not.this%err%ok) then
            err=this%err
            return
        end if
        call check_assembly(this%patches,this%npatch,this%connections,this%nconnection,3,err,rtol,atol,selected=selected)
    end subroutine

    !===============================================================================
    !> author: Seyed Ali Ghasemi
    !> license: BSD 3-Clause
    !> Validate the stored volume patches, their oriented interfaces and homogeneous continuity residuals.
    !! See `valid_multipatch` for the residual test used by geometry sensitivity assembly.
    pure function is_valid_volume(this, rtol, atol) result(ok)
        class(nurbs_multipatch_volume), intent(in) :: this
        real(rk), intent(in), optional :: rtol
            !! Relative trace and homogeneous-residual tolerance; default `sqrt(epsilon(rk))`.
        real(rk), intent(in), optional :: atol
            !! Absolute homogeneous-residual tolerance; default zero.
        logical :: ok

        ok=this%err%ok
        if (ok) ok=valid_multipatch(this%patches,this%npatch,this%connections,this%nconnection,3,rtol,atol)
    end function
    !===============================================================================


    !===============================================================================
    !> author: Seyed Ali Ghasemi
    !> license: BSD 3-Clause
    !> Sample every volume patch with common directional sampling arguments.
    !! Arguments are forwarded unchanged to [[nurbs_volume:create]]. Any patch
    !! failure keeps the original patch diagnostic.
    pure subroutine create_volume(this, res1, res2, res3, Xt1, Xt2, Xt3, Xt)
        class(nurbs_multipatch_volume), intent(inout) :: this
        integer, intent(in), optional :: res1, res2, res3
        real(rk), intent(in), contiguous, optional :: Xt1(:), Xt2(:), Xt3(:)
        real(rk), intent(in), contiguous, optional :: Xt(:,:)
        integer :: i

        call require_patches(3,this%npatch,this%err)
        if (.not.this%err%ok) return
        do i = 1, this%get_npatch()
            call this%patches(i)%create(res1=res1, res2=res2, res3=res3, Xt1=Xt1, Xt2=Xt2, Xt3=Xt3, Xt=Xt)
            if (.not. this%patches(i)%err%ok) then
                this%err=this%patches(i)%err
                return
            end if
        end do
    end subroutine
    !===============================================================================


    !===============================================================================
    !> author: Seyed Ali Ghasemi
    !> license: BSD 3-Clause
    !> Sample every volume patch with one common directional resolution.
    !!
    !! `res=[n_u,n_v,n_w]` is broadcast before connected tangential directions
    !! are synchronized. This rank-one overload complements the legacy
    !! `res1/res2/res3` keywords without changing their behavior.
    pure subroutine create_volume_uniform(this, res, synchronize)
        class(nurbs_multipatch_volume), intent(inout) :: this
        integer, intent(in), contiguous :: res(:)
            !! Three positive directional sample counts.
        logical, intent(in), optional :: synchronize
            !! Synchronize connected tangential counts; default is true.
        if (.not.this%err%ok) return
        if (size(res)/=3) then
            call invalid_counts(this%err)
            return
        end if
        call create_volume_patches(this,spread(res,2,this%npatch),synchronize)
    end subroutine
    !===============================================================================


    !===============================================================================
    !> author: Seyed Ali Ghasemi
    !> license: BSD 3-Clause
    !> Sample volume patches with independent directional resolutions.
    !!
    !! `res(d,k)` requests the sample count in parameter direction `d` of patch
    !! `k`. With synchronization enabled, requested counts are lower bounds.
    !! The largest count in every transitive connected tangential-direction
    !! component is propagated after applying each face-axis swap. Reversal and
    !! flips change parameter order but not the count.
    pure subroutine create_volume_patches(this, res, synchronize)
        class(nurbs_multipatch_volume), intent(inout) :: this
        integer, intent(in), contiguous :: res(:,:)
            !! Positive resolution matrix with shape `[3,npatch]`.
        logical, intent(in), optional :: synchronize
            !! Synchronize connected tangential counts; default is true.
        integer, allocatable :: resolution(:,:)
        integer :: i

        call interface_sampling(3,this%npatch,this%connections,this%nconnection,res,synchronize,resolution,this%err)
        if (.not.this%err%ok) return
        do i = 1, this%get_npatch()
            call this%patches(i)%create(&
                res1 = resolution(1,i),&
                res2 = resolution(2,i),&
                res3 = resolution(3,i))
            if (.not. this%patches(i)%err%ok) then
                this%err=this%patches(i)%err
                return
            end if
        end do
    end subroutine
    !===============================================================================


    !===============================================================================
    !> author: Seyed Ali Ghasemi
    !> license: BSD 3-Clause
    !> Choose volume-patch resolutions from a physical target edge size.
    !!
    !! In each parameter direction, the estimator takes the longest
    !! corresponding control-polygon line and applies
    !! \(n=\min(n_{\max},\max(n_{\min},1+\lceil L/h\rceil))\).
    !! Connected tangential directions are subsequently synchronized unless
    !! disabled. This is a scale-aware visualization-density estimate, not a
    !! certified volumetric tessellation error bound.
    pure subroutine create_volume_automatic(this, target_size, min_res, max_res, synchronize)
        class(nurbs_multipatch_volume), intent(inout) :: this
        real(rk), intent(in) :: target_size
            !! Positive finite target physical edge size.
        integer, intent(in), contiguous, optional :: min_res(:)
            !! Three minimum directional counts; defaults to `[2,2,2]`.
        integer, intent(in), contiguous, optional :: max_res(:)
            !! Three maximum directional counts; defaults to the integer range limit.
        logical, intent(in), optional :: synchronize
            !! Synchronize connected tangential counts; default is true.
        integer, allocatable :: res(:,:)
        type(debug) :: status

        if (.not.this%err%ok) return
        call this%target_samples(target_size,res,status,min_res,max_res)
        if (.not.status%ok) then
            this%err=status
            return
        end if
        call create_volume_patches(this, res, synchronize)
    end subroutine

    !> Estimate physical sizing without sampling or mutating the assembly.
    pure subroutine target_samples(this,target_size,res,err,min_res,max_res)
        class(nurbs_multipatch_volume), intent(in) :: this
        real(rk), intent(in) :: target_size
            !! Positive finite target physical edge size.
        integer, intent(in), contiguous, optional :: min_res(:)
            !! Three minimum directional counts; defaults to `[2,2,2]`.
        integer, intent(in), contiguous, optional :: max_res(:)
            !! Three maximum directional counts; defaults to the integer range limit.
        type(debug), intent(inout) :: err
        integer, allocatable, intent(out) :: res(:,:)
        real(rk) :: delta, length(3), line_length, segment
        integer :: c, i, j, k, maximum(3), minimum(3), nc(3), ncoord, p

        call sampling_bounds(this%npatch,target_size,min_res,max_res,minimum,maximum,err)
        if (.not.err%ok) return
        allocate(res(3,this%get_npatch()))
        do p = 1, this%get_npatch()
            nc = this%patches(p)%get_nc()
            ncoord = size(this%patches(p)%get_Xc(1))
            length = 0.0_rk
            do k = 1, nc(3)
                do j = 1, nc(2)
                    line_length = 0.0_rk
                    do i = 2, nc(1)
                        segment = 0.0_rk
                        do c = 1, ncoord
                            delta = this%patches(p)%get_Xc(i + nc(1)*(j-1 + nc(2)*(k-1)),c) - &
                                this%patches(p)%get_Xc(i-1 + nc(1)*(j-1 + nc(2)*(k-1)),c)
                            segment = hypot(segment, delta)
                        end do
                        line_length = line_length + segment
                    end do
                    length(1) = max(length(1),line_length)
                end do
            end do
            do k = 1, nc(3)
                do i = 1, nc(1)
                    line_length = 0.0_rk
                    do j = 2, nc(2)
                        segment = 0.0_rk
                        do c = 1, ncoord
                            delta = this%patches(p)%get_Xc(i + nc(1)*(j-1 + nc(2)*(k-1)),c) - &
                                this%patches(p)%get_Xc(i + nc(1)*(j-2 + nc(2)*(k-1)),c)
                            segment = hypot(segment, delta)
                        end do
                        line_length = line_length + segment
                    end do
                    length(2) = max(length(2),line_length)
                end do
            end do
            do j = 1, nc(2)
                do i = 1, nc(1)
                    line_length = 0.0_rk
                    do k = 2, nc(3)
                        segment = 0.0_rk
                        do c = 1, ncoord
                            delta = this%patches(p)%get_Xc(i + nc(1)*(j-1 + nc(2)*(k-1)),c) - &
                                this%patches(p)%get_Xc(i + nc(1)*(j-1 + nc(2)*(k-2)),c)
                            segment = hypot(segment, delta)
                        end do
                        line_length = line_length + segment
                    end do
                    length(3) = max(length(3),line_length)
                end do
            end do
            res(:,p) = sample_count(length,target_size,minimum,maximum)
        end do
    end subroutine
    !===============================================================================


    !===============================================================================
    !> author: Seyed Ali Ghasemi
    !> license: BSD 3-Clause
    !> Report whether at least one active patch uses nonuniform rational weights.
    pure elemental logical function is_rational_volume(this) result(r)
        class(nurbs_multipatch_volume), intent(in) :: this
        integer :: i

        r = .false.
        do i = 1, this%get_npatch()
            if (this%patches(i)%is_rational()) then
                r = .true.
                return
            end if
        end do
    end function
    !===============================================================================


    !===============================================================================
    !> author: Seyed Ali Ghasemi
    !> license: BSD 3-Clause
    !> Export patch control lattices in legacy VTK format.
    !!
    !! By default patch `i` is written as `<prefix>_Xc_<i>.vtk`. With
    !! `combined=.true.`, all cells are written to `<prefix>_Xc.vtk` and retain
    !! their one-based owner in the cell field `patch_id`.
    impure subroutine export_Xc_volume(this, prefix, encoding, combined)
        class(nurbs_multipatch_volume), intent(inout) :: this
        character(len=*), intent(in) :: prefix
        character(len=*), intent(in), optional :: encoding
        logical, intent(in), optional :: combined
        character(len=512) :: vtkfile
        integer :: i

        if (.not. this%err%ok) return

        if (present(combined)) then
            if (combined) then
                vtkfile = trim(prefix)//"_Xc.vtk"
                call export_combined_volume(&
                    this     = this,&
                    filename = vtkfile,&
                    source   = "Xc",&
                    encoding = encoding)
                return
            end if
        end if
        do i = 1, this%get_npatch()
            write(vtkfile, "(a,a,i0,a)") trim(prefix), "_Xc_", i, ".vtk"
            call this%patches(i)%export_Xc(vtkfile, encoding=encoding)
            if (.not.this%patches(i)%err%ok) then
                this%err=this%patches(i)%err
                return
            end if
        end do
    end subroutine
    !===============================================================================


    !===============================================================================
    !> author: Seyed Ali Ghasemi
    !> license: BSD 3-Clause
    !> Export cached patch geometry in legacy VTK format.
    !!
    !! By default patch `i` is written as `<prefix>_Xg_<i>.vtk`. With
    !! `combined=.true.`, all cells are written to `<prefix>_Xg.vtk` and retain
    !! their one-based owner in the cell field `patch_id`.
    impure subroutine export_Xg_volume(this, prefix, encoding, combined)
        class(nurbs_multipatch_volume), intent(inout) :: this
        character(len=*), intent(in) :: prefix
        character(len=*), intent(in), optional :: encoding
        logical, intent(in), optional :: combined
        character(len=512) :: vtkfile
        integer :: i

        if (.not. this%err%ok) return

        if (present(combined)) then
            if (combined) then
                vtkfile = trim(prefix)//"_Xg.vtk"
                call export_combined_volume(&
                    this     = this,&
                    filename = vtkfile,&
                    source   = "Xg",&
                    encoding = encoding)
                return
            end if
        end if
        do i = 1, this%get_npatch()
            write(vtkfile, "(a,a,i0,a)") trim(prefix), "_Xg_", i, ".vtk"
            call this%patches(i)%export_Xg(vtkfile, encoding=encoding)
            if (.not.this%patches(i)%err%ok) then
                this%err=this%patches(i)%err
                return
            end if
        end do
    end subroutine
    !===============================================================================


    !===============================================================================
    !> author: Seyed Ali Ghasemi
    !> license: BSD 3-Clause
    !> Export parameter lines mapped into every volume patch.
    !!
    !! By default patch `i` is written as `<prefix>_Xth_<i>.vtk`. With
    !! `combined=.true.`, all line segments are written to
    !! `<prefix>_Xth.vtk` with cell field `patch_id`.
    impure subroutine export_Xth_in_Xg_volume(this, prefix, res, encoding, combined)
        class(nurbs_multipatch_volume), intent(inout) :: this
        character(len=*), intent(in) :: prefix
        integer, intent(in), optional :: res
        character(len=*), intent(in), optional :: encoding
        logical, intent(in), optional :: combined
        character(len=512) :: vtkfile
        integer :: i

        if (.not. this%err%ok) return

        if (present(combined)) then
            if (combined) then
                vtkfile = trim(prefix)//"_Xth.vtk"
                call export_combined_volume(&
                    this     = this,&
                    filename = vtkfile,&
                    source   = "Xth",&
                    res      = res,&
                    encoding = encoding)
                return
            end if
        end if
        do i = 1, this%get_npatch()
            write(vtkfile, "(a,a,i0,a)") trim(prefix), "_Xth_", i, ".vtk"
            call this%patches(i)%export_Xth_in_Xg(vtkfile, res=res, encoding=encoding)
            if (.not.this%patches(i)%err%ok) then
                this%err=this%patches(i)%err
                return
            end if
        end do
    end subroutine
    !===============================================================================


    !===============================================================================
    !> author: Seyed Ali Ghasemi
    !> license: BSD 3-Clause
    !> Apply one x-y-z Euler rotation in degrees to every control lattice.
    !!
    !! Cached physical samples are not changed.
    pure subroutine rotate_Xc_volume(this, alpha, beta, theta)
        class(nurbs_multipatch_volume), intent(inout) :: this
        real(rk), intent(in) :: alpha, beta, theta

        if (.not.this%err%ok.or.this%npatch<1) return
        call transform_volume_set(this%patches(:this%npatch),this%err,angles=[alpha,beta,theta],samples=.false.)
    end subroutine
    !===============================================================================


    !===============================================================================
    !> author: Seyed Ali Ghasemi
    !> license: BSD 3-Clause
    !> Apply one x-y-z Euler rotation in degrees to every sampled patch.
    !!
    !! Control points are not changed.
    pure subroutine rotate_Xg_volume(this, alpha, beta, theta)
        class(nurbs_multipatch_volume), intent(inout) :: this
        real(rk), intent(in) :: alpha, beta, theta

        if (.not.this%err%ok.or.this%npatch<1) return
        call transform_volume_set(this%patches(:this%npatch),this%err,angles=[alpha,beta,theta],samples=.true.)
    end subroutine
    !===============================================================================


    !===============================================================================
    !> author: Seyed Ali Ghasemi
    !> license: BSD 3-Clause
    !> Translate every patch control lattice by physical vector `vec`.
    !!
    !! Cached physical samples are not changed.
    pure subroutine translate_Xc_volume(this, vec)
        class(nurbs_multipatch_volume), intent(inout) :: this
        real(rk), intent(in), contiguous :: vec(:)

        if (.not.this%err%ok.or.this%npatch<1) return
        call transform_volume_set(this%patches(:this%npatch),this%err,translation=vec,samples=.false.)
    end subroutine
    !===============================================================================


    !===============================================================================
    !> author: Seyed Ali Ghasemi
    !> license: BSD 3-Clause
    !> Translate every patch's cached samples by physical vector `vec`.
    !!
    !! Control points are not changed.
    pure subroutine translate_Xg_volume(this, vec)
        class(nurbs_multipatch_volume), intent(inout) :: this
        real(rk), intent(in), contiguous :: vec(:)

        if (.not.this%err%ok.or.this%npatch<1) return
        call transform_volume_set(this%patches(:this%npatch),this%err,translation=vec,samples=.true.)
    end subroutine
    !===============================================================================
    !> Read the current volume samples as one hex mesh. Call create to sample the patches first.
    !! Only recorded interfaces share node IDs. Cell rows retain patch and local element order.
    subroutine get_conforming_mesh(this,points,cells,error,diagnostic)
        type(debug), optional, intent(out) :: diagnostic
        type(debug) :: issue
        class(nurbs_multipatch_volume), intent(in) :: this
        real(rk), allocatable, intent(out) :: points(:,:)
        integer, allocatable, intent(out) :: cells(:,:)
        character(:), allocatable, intent(out) :: error
        type(structured_mesh_part), allocatable :: parts(:)
        type(multipatch_connection), allocatable :: no_joins(:)
        integer :: i

        issue=this%err
        call require_patches(3,this%npatch,issue)
        if (.not.issue%ok) then
            call mesh_result(issue,error,diagnostic)
            return
        end if
        allocate(parts(this%npatch))
        do i=1,this%npatch
            associate(patch=>this%patches(i))
                parts(i)%samples=patch%get_ng()
                if (any(parts(i)%samples<2)) then
                    call missing_samples(issue)
                    call mesh_result(issue,error,diagnostic)
                    return
                end if
                parts(i)%points=patch%get_Xg()
                parts(i)%cells=patch%get_elem_Xg_vis()
            end associate
        end do
        if (this%nconnection>0) then
            call join_volume_mesh(parts,this%connections(:this%nconnection),points,cells,error,diagnostic)
        else
            allocate(no_joins(0))
            call join_volume_mesh(parts,no_joins,points,cells,error,diagnostic)
        end if
    end subroutine get_conforming_mesh

    !> Check that oriented faces have compatible sample counts. Patch IDs index the columns of samples.
    subroutine check_volume_mesh_joins(samples,joins,error,diagnostic)
        integer,intent(in) :: samples(:,:)
        type(multipatch_connection),intent(in) :: joins(:)
        character(:),allocatable,intent(out) :: error
        type(debug),optional,intent(out) :: diagnostic
        type(debug) :: issue

        call check_mesh_joins(3,samples,joins,issue)
        call mesh_result(issue,error,diagnostic)
    end subroutine check_volume_mesh_joins

    subroutine mesh_result(issue,error,diagnostic)
        type(debug),intent(in) :: issue
        character(:),allocatable,intent(out) :: error
        type(debug),optional,intent(out) :: diagnostic

        error=trim(issue%get_message())
        if(present(diagnostic))diagnostic=issue
    end subroutine

    pure subroutine missing_samples(issue)
        type(debug),intent(out) :: issue

        call issue%set(code=1506,category="mesh",location="check_volume_mesh_joins",severity=debug_error, &
            message="A structured mesh needs sample counts on each patch.", &
            suggestion="Use at least two samples per active direction and one on each unused axis.")
    end subroutine

    subroutine check_mesh_joins(ndim,samples,joins,issue)
        integer,intent(in) :: ndim,samples(:,:)
        type(multipatch_connection),intent(in) :: joins(:)
        type(debug),intent(out) :: issue
        integer :: join,a,b,axes_a(3),axes_b(3)

        if(ndim<1.or.ndim>3)then
            call issue%set(code=1507,category="mesh",location="check_volume_mesh_joins",severity=debug_error, &
                message="The mesh dimension is unsupported.",suggestion="Choose structured line, quad or hex elements.")
            return
        end if
        if(size(samples,2)<1.or.size(samples,1)/=3)then
            call missing_samples(issue)
            return
        end if
        if(any(samples(:ndim,:)<2).or.any(samples(ndim+1:,:)/=1))then
            call missing_samples(issue)
            return
        end if
        do join=1,size(joins)
            associate(seam=>joins(join))
                call check_sample_axes(seam,size(samples,2),ndim,axes_a,axes_b,issue)
                if(.not.issue%ok)return
                if(ndim==1)cycle
                a=seam%get_patch_a()
                b=seam%get_patch_b()
                if(any(samples(axes_a(:ndim-1),a)/=samples(axes_b(:ndim-1),b)))then
                    call check_mesh_conformity(.true.,issue)
                    return
                end if
            end associate
        end do
    end subroutine check_mesh_joins

    !> Stitch sampled native hex patches along recorded faces, retaining source patch and cell order.
    subroutine join_volume_mesh(parts,joins,connected_points,connected_cells,error,diagnostic)
        class(structured_mesh_part),intent(in) :: parts(:)
        type(multipatch_connection),intent(in) :: joins(:)
        character(:),allocatable,intent(out) :: error
        integer,allocatable,intent(out) :: connected_cells(:,:)
        real(rk),allocatable,intent(out) :: connected_points(:,:)
        type(debug),optional,intent(out) :: diagnostic
        call join_structured_mesh(3,parts,joins,connected_points,connected_cells,error,diagnostic)
    end subroutine join_volume_mesh

    !> Join line, quad or hex parts with the same oriented node numbering.
    subroutine join_structured_mesh(ndim,parts,joins,connected_points,connected_cells,error,diagnostic)
        integer,intent(in) :: ndim
        class(structured_mesh_part),intent(in) :: parts(:)
        type(multipatch_connection),intent(in) :: joins(:)
        character(:),allocatable,intent(out) :: error
        integer,allocatable,intent(out) :: connected_cells(:,:)
        real(rk),allocatable,intent(out) :: connected_points(:,:)
        type(debug),optional,intent(out) :: diagnostic
        integer,allocatable :: node_map(:),cells(:,:)
        integer :: node_offsets(0:size(parts)),cell_offsets(0:size(parts))
        real(rk),allocatable :: points(:,:)
        integer :: part,i,j,offset_node,offset_cell,local,used(8),filled,global,width

        type(debug) :: issue

        call mesh_node_map(ndim,parts,joins,node_offsets,cell_offsets,node_map,issue,check_positions=.true.)
        if(.not.issue%ok)then
            call mesh_result(issue,error,diagnostic)
            return
        end if
        width=2**ndim
        allocate(points(maxval(node_map),3),cells(cell_offsets(size(parts)),width))
        filled=0
        do part=1,size(parts)
            offset_node=node_offsets(part-1)
            offset_cell=cell_offsets(part-1)
            associate(item=>parts(part))
                do local=1,size(item%points,1)
                    global=node_map(offset_node+local)
                    if(global<=filled)cycle
                    points(global,:)=item%points(local,:)
                    filled=global
                end do
                do i=1,size(item%cells,1)
                    used(:width)=node_map(offset_node+item%cells(i,:))
                    do j=2,width
                        if(any(used(:j-1)==used(j)))then
                            call issue%set(code=1508,category="mesh",location="join_structured_mesh",severity=debug_error, &
                                message="A joined cell has repeated node indices.", &
                                suggestion="Check for collapsed cells or increase the periodic sample count.")
                            call mesh_result(issue,error,diagnostic)
                            return
                        end if
                    end do
                    cells(offset_cell+i,:)=used(:width)
                end do
            end associate
        end do
        call move_alloc(points,connected_points)
        call move_alloc(cells,connected_cells)
        error=''
    end subroutine join_structured_mesh

    !> Compare saved hex connectivity with the numbering induced by the current patch interfaces.
    logical function volume_mesh_matches(parts,joins,cells) result(matches)
        class(structured_mesh_part),intent(in) :: parts(:)
        type(multipatch_connection),intent(in) :: joins(:)
        integer,intent(in) :: cells(:,:)
        integer :: node_offsets(0:size(parts)),cell_offsets(0:size(parts)),part,corner
        integer,allocatable :: node_map(:)
        type(debug) :: issue

        matches=.false.
        call mesh_node_map(3,parts,joins,node_offsets,cell_offsets,node_map,issue,check_positions=.false.)
        if(.not.issue%ok)return
        if(any(shape(cells)/=[cell_offsets(size(parts)),8]))return
        do part=1,size(parts)
            do corner=1,8
                if(any(cells(cell_offsets(part-1)+1:cell_offsets(part),corner)/= &
                    node_map(node_offsets(part-1)+parts(part)%cells(:,corner))))return
            end do
        end do
        matches=.true.
    end function volume_mesh_matches

    subroutine mesh_node_map(ndim,parts,joins,node_offsets,cell_offsets,node_map,issue,check_positions)
        integer,intent(in) :: ndim
        logical,intent(in) :: check_positions
        class(structured_mesh_part),intent(in) :: parts(:)
        type(multipatch_connection),intent(in) :: joins(:)
        integer,intent(out) :: node_offsets(0:),cell_offsets(0:)
        integer,allocatable,intent(out) :: node_map(:)
        type(debug),intent(out) :: issue
        integer,allocatable :: parent(:),face_a(:),face_b(:)
        integer :: sample_nodes,part_cells,part,i,join,a,b
        real(rk) :: scales(size(parts)),scale,delta

        call check_mesh_joins(ndim,reshape([(parts(part)%samples,part=1,size(parts))],[3,size(parts)]),joins,issue)
        if(.not.issue%ok)return
        node_offsets(0)=0
        cell_offsets(0)=0
        do part=1,size(parts)
            associate(item=>parts(part))
                if(.not.valid_mesh_part(item,ndim))then
                    call issue%set(code=1509,category="mesh",location="join_structured_mesh",severity=debug_error, &
                        message="The mesh does not contain the expected native sample data.", &
                        suggestion="Recreate the samples and connectivity using the same directional counts.")
                    return
                end if
                sample_nodes=size(item%points,1)
                part_cells=size(item%cells,1)
                if(check_positions)then
                    if(.not.all(ieee_is_finite(item%points)))then
                        call issue%set(code=1510,category="mesh",location="join_structured_mesh",severity=debug_error, &
                            message="A mesh node has a nonfinite coordinate.", &
                            suggestion="Check the patch coordinates and weights before resampling.")
                        return
                    end if
                    scales(part)=max(maxval(abs(item%points)),tiny(1.0_rk))
                end if
                if(sample_nodes>huge(1)-node_offsets(part-1).or.part_cells>huge(1)-cell_offsets(part-1))then
                    call sampling_limit(issue)
                    return
                end if
                node_offsets(part)=node_offsets(part-1)+sample_nodes
                cell_offsets(part)=cell_offsets(part-1)+part_cells
            end associate
        end do

        parent=[(i,i=1,node_offsets(size(parts)))]
        do join=1,size(joins)
            associate(seam=>joins(join))
                a=seam%get_patch_a()
                b=seam%get_patch_b()
                select case(ndim)
                case(1)
                    call boundary_index(parts(a)%samples(1),seam%get_side_a(),.false.,face_a)
                    call boundary_index(parts(b)%samples(1),seam%get_side_b(),.false.,face_b)
                case(2)
                    call boundary_index(parts(a)%samples(:2),seam%get_side_a(),.false.,face_a)
                    call boundary_index(parts(b)%samples(:2),seam%get_side_b(),seam%is_reversed(),face_b)
                case default
                    call boundary_index(parts(a)%samples,seam%get_side_a(),.false.,.false.,[.false.,.false.],face_a)
                    call boundary_index(parts(b)%samples,seam%get_side_b(),seam%is_reversed(),seam%is_swapped(), &
                        seam%is_flipped([1,2]),face_b)
                end select
                if(check_positions)then
                    scale=max(scales(a),scales(b))
                    delta=maxval(abs(parts(a)%points(face_a,:)-parts(b)%points(face_b,:)))
                    if(delta>512.0_rk*epsilon(1.0_rk)*scale)then
                        call issue%set(code=1511,category="mesh",location="join_structured_mesh",severity=debug_error, &
                            message="Mesh samples do not coincide across a planned join.", &
                            suggestion="Verify patch positions, face orientation and matching sample parameters.")
                        return
                    end if
                end if
                do i=1,size(face_a)
                    call disjoint_set_union(parent,node_offsets(a-1)+face_a(i),node_offsets(b-1)+face_b(i))
                end do
            end associate
        end do
        call disjoint_set_map(parent,node_map)
    end subroutine mesh_node_map

    pure logical function valid_mesh_part(item,ndim) result(valid)
        class(structured_mesh_part),intent(in) :: item
        integer,intent(in) :: ndim
        integer :: nodes

        valid=.false.
        if(.not.allocated(item%points).or..not.allocated(item%cells))return
        if(size(item%points,2)/=3.or.size(item%cells,2)/=2**ndim)return
        nodes=size(item%points,1)
        if(int(item%samples(1),int64)*item%samples(2)>nodes)return
        if(product(int(item%samples,int64))/=nodes.or.product(int(item%samples(:ndim)-1,int64))/=size(item%cells,1))return
        valid=all(item%cells>=1.and.item%cells<=nodes)
    end function

end module forcad_multipatch_volume
