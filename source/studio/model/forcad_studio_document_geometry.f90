! Project operations resolve live targets, then use the same staged edits as the UI.
submodule (forcad_studio_document) forcad_studio_document_geometry
    use, intrinsic :: iso_c_binding, only: c_double
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
    use forcad_core, only: topology
    use forcad_studio_patch, only: single_patch_controls
    use forcad_studio_construction, only: profile_dimension,resolve_construction_profile
    use forcad_studio_boundary_ops, only: publish_boundary_feature,boundary_action
    use forcad_studio_core_volumes, only: stage_radial_volume
    use forcad_studio_patch_groups, only: publish_constructed_assembly,extend_assembly_face
    use forcad_studio_multipatch, only: multipatch_join
    use forcad_studio_multipatch_refine, only: edit_document_knots,move_document_knots
    use forcad_studio_multipatch_tools, only: multipatch_controls_t,read_document_multipatch_controls, &
        joined_patch_assembly,assembly_control_id,commit_document_multipatch_controls
    use forcad_studio_scene, only: refresh_studio_scene
    implicit none(type,external)

contains

    module procedure read_curve
        call read_geometry(self,item,1,value)
    end procedure read_curve

    module procedure read_surface
        call read_geometry(self,item,2,value)
    end procedure read_surface

    module procedure read_volume
        call read_geometry(self,item,3,value)
    end procedure read_volume

    subroutine read_geometry(self,item,rank,value)
        class(project_document), target, intent(inout) :: self
        type(selection_target_t), intent(in) :: item
        integer, intent(in) :: rank
        class(*), intent(out) :: value
        type(studio_document_t), pointer :: native
        type(studio_native_patch) :: restricted
        character(:), allocatable :: error

        native=>self%storage()
        error='Choose an existing patch, edge or face of the requested dimension.'
        if(profile_dimension(item)==rank.and.self%exists(item))then
            if(item%is_patch())then
                if(native%patches%geometry(rank,item%id,value))error=''
            else
                call resolve_construction_profile(item,restricted,error,native%patches)
                if(len(error)==0)then
                    select type(g=>restricted%geometry)
                    type is(curve_t)
                        select type(value)
                        type is(curve_t)
                            value=g
                        end select
                    type is(surface_t)
                        select type(value)
                        type is(surface_t)
                            value=g
                        end select
                    end select
                end if
            end if
        end if
        call self%report('geometry',error)
    end subroutine read_geometry

    module procedure document_fillet
        call build_boundary(self,3,[source],item,name,corners=corners,distance=radius)
    end procedure document_fillet

    module procedure document_chamfer
        call build_boundary(self,4,[source],item,name,corners=corners,distance=distance,second_distance=second_distance)
    end procedure document_chamfer

    module procedure document_fill_surface
        call build_boundary(self,1,boundaries,item,name,auto_arrange=auto_arrange,anchor=anchor)
    end procedure document_fill_surface

    module procedure document_fill_volume
        call build_boundary(self,2,boundaries,item,name,auto_arrange=auto_arrange,anchor=anchor)
    end procedure document_fill_volume

    subroutine build_boundary(self,mode,sources,item,name,corners,distance,second_distance,auto_arrange,anchor)
        class(project_document), target, intent(inout) :: self
        integer, intent(in) :: mode
        type(selection_target_t), intent(in) :: sources(:)
        type(selection_target_t), intent(out) :: item
        character(*), intent(in) :: name
        integer, optional, intent(in) :: corners(:),anchor
        real(rk), optional, intent(in) :: distance,second_distance
        logical, optional, intent(in) :: auto_arrange
        type(studio_document_t), pointer :: native
        integer :: kind,created
        real(rk) :: length
        character(:), allocatable :: error
        type(debug) :: issue

        native=>self%storage()
        length=0.0_rk
        if(present(distance))length=distance
        call publish_boundary_feature(native%patches,mode,sources,0,length,name,kind,created,error, &
            corners,second_distance,auto_arrange,anchor,diagnostic=issue)
        call self%constructed(kind,item,trim(boundary_action(mode)),error,issue)
    end subroutine build_boundary

    module procedure document_radial
        type(studio_document_t), pointer :: native
        type(studio_native_patch), allocatable :: patches(:)
        character(96), allocatable :: names(:)
        type(multipatch_join), allocatable :: joins(:)
        integer :: id
        type(debug) :: issue
        character(:), allocatable :: error

        native=>self%storage()
        call stage_radial_volume(levels,patches,names,joins,error,frame,issue)
        if(len(error)==0)call publish_constructed_assembly(native%multipatches,name,patches,names,joins,id,error, &
            catalog=native%patches,diagnostic=issue)
        if(len(error)==0)then
            call group%multipatch(id)
            call refresh_studio_scene(native%scene,native%patches)
        end if
        call self%report('radial',error,issue)
    end procedure document_radial

    module procedure document_extend_face
        type(studio_document_t), pointer :: native
        integer :: id
        type(debug) :: issue
        character(:), allocatable :: error

        native=>self%storage()
        error='Choose a volume multipatch and an existing volume member.'
        if(group%is_multipatch().and.source%is_patch().and.source%rank==3)then
            call extend_assembly_face(native%multipatches,group%id,source%id,side,vector,name,id,issue,native%patches,native%meshes)
            error=''
            if(issue%has_error())error=trim(issue%get_message())
            if(len(error)==0)then
                call item%patch(3,id)
                call refresh_studio_scene(native%scene,native%patches)
            end if
        end if
        call self%report('extend_face',error,issue)
    end procedure document_extend_face

    module procedure document_insert_knots
        call change_knots(self,item,axis,parameter,count,.false.,accepted)
    end procedure document_insert_knots

    module procedure document_remove_knots
        call change_knots(self,item,axis,parameter,count,.true.,accepted,tolerance,error_bound)
    end procedure document_remove_knots

    logical function active_axis(self,item,axis,operation) result(valid)
        class(project_document), target, intent(inout) :: self
        type(selection_target_t), intent(in) :: item
        integer, intent(in) :: axis
        character(*), intent(in) :: operation

        valid=item%is_patch().and.self%exists(item).and.axis>=1.and.axis<=item%rank
        if(.not.valid)call self%report(operation,'Choose an active parameter direction on an existing patch.')
    end function active_axis

    subroutine change_knots(self,item,axis,parameter,count,remove,accepted,tolerance,error_bound)
        class(project_document), target, intent(inout) :: self
        type(selection_target_t), intent(in) :: item
        integer, intent(in) :: axis
        real(rk), intent(in) :: parameter
        integer, optional, intent(in) :: count
        logical, intent(in) :: remove
        integer, optional, intent(out) :: accepted
        type(studio_document_t), pointer :: native
        real(rk),optional,intent(in) :: tolerance
        real(rk),optional,intent(out) :: error_bound
        integer :: copies,done
        type(debug) :: issue
        character(:), allocatable :: error
        character(12) :: operation

        if(present(accepted))accepted=0
        if(present(error_bound))error_bound=0.0_rk
        operation=merge('remove_knots','insert_knots',remove)
        if(.not.active_axis(self,item,axis,operation))return
        copies=1
        if(present(count))copies=count
        if(copies<1.or..not.ieee_is_finite(parameter))then
            call self%report(operation,'Use a finite parameter and a positive knot count.')
            return
        end if
        native=>self%storage()
        call edit_document_knots(native,item%rank,item%id,axis,real(parameter,c_double),copies,remove,done,error,issue, &
            tolerance,error_bound)
        if(present(accepted))accepted=done
        call self%report(operation,error,issue)
    end subroutine change_knots

    module procedure document_set_knots
        type(studio_document_t), pointer :: native
        type(debug) :: issue
        character(:), allocatable :: error
        logical :: changed

        if(.not.active_axis(self,item,axis,'set_knots'))return
        native=>self%storage()
        call move_document_knots(native,item%rank,item%id,axis,real(knots,c_double),changed,error,issue)
        call self%report('set_knots',error,issue)
    end procedure document_set_knots

    module procedure document_reparameterize
        type(studio_document_t), pointer :: native
        type(debug) :: issue
        character(:), allocatable :: error
        logical :: changed

        if(.not.active_axis(self,item,axis,'reparameterize'))return
        native=>self%storage()
        call native%patches%commit_interval(item%rank,axis,real(lower,c_double),real(upper,c_double),changed,error,item%id,issue)
        call self%report('reparameterize',error,issue)
    end procedure document_reparameterize

    ! A shared ID belongs to one assembled control map. The document revision
    ! also covers membership or connection edits that leave patches untouched.
    module procedure document_control
        real(rk) :: point(3),current_weight
        call access_control(self,item,index,point,current_weight,.false.)
        position=point
        weight=current_weight
        if(present(revision))revision=self%revision()
    end procedure document_control

    module procedure document_set_control
        real(rk) :: point(3),current_weight
        if(present(revision))then
            if(revision/=self%revision())then
                call self%report('set_control','The control lattice has changed. Read the control again.')
                return
            end if
        end if
        call access_control(self,item,index,point,current_weight,.true.,position,offset,weight,frame)
    end procedure document_set_control

    subroutine access_control(self,item,index,point,current_weight,editing,position,offset,weight,frame)
        class(project_document), target, intent(inout) :: self
        type(selection_target_t), intent(in) :: item
        integer, intent(in) :: index
        real(rk), intent(out) :: point(3),current_weight
        logical, intent(in) :: editing
        real(rk), optional, intent(in) :: position(3),offset(3),weight
        type(frame_t), optional, intent(in) :: frame
        type(frame_t) :: basis
        type(studio_document_t), pointer :: native
        type(single_patch_controls) :: local
        type(multipatch_controls_t) :: shared
        integer :: group,id
        logical :: valid,changed
        type(debug) :: issue
        real(rk) :: target(3),new_weight
        character(:), allocatable :: error,operation

        operation='control'
        if(editing)operation='set_control'
        point=0.0_rk
        current_weight=0.0_rk
        native=>self%storage()
        if(index<1.or..not.self%exists(item).or..not.(item%is_patch().or.item%is_multipatch()))then
            call self%report(operation,'Select an existing patch or multipatch and a positive control index.')
            return
        end if
        id=index
        group=item%id
        if(item%is_patch())then
            call native%patches%read_controls(item%rank,local,variant=item%id)
            if(.not.local%valid)then
                call self%report(operation,'The control net is unavailable.')
                return
            end if
            if(index>size(local%weights))then
                call self%report(operation,'Choose an existing patch control.')
                return
            end if
            point=real(local%points(:,index),rk)
            current_weight=real(local%weights(index),rk)
            group=0
            if(editing)group=joined_patch_assembly(native,item%rank,item%id)
        end if
        if(group>0)then
            call read_document_multipatch_controls(native,group,shared)
            if(.not.shared%valid)then
                call self%report(operation,shared%message)
                return
            end if
            if(item%is_patch())id=assembly_control_id(shared,item%id,index)
            if(id<1.or.id>size(shared%weights))then
                call self%report(operation,'Choose an existing multipatch control.')
                return
            end if
            point=real(shared%points(:,id),rk)
            if(.not.item%is_patch())current_weight=real(shared%weights(id),rk)
        end if
        if(.not.editing)then
            call self%report(operation,'')
            return
        end if
        target=point
        if(present(position).or.present(offset))then
            if(present(frame))basis=frame
            call basis%resolve_edit(point,target,valid,position,offset)
            if(.not.valid)then
                call self%report(operation,'Use one finite position or offset in a valid frame.')
                return
            end if
        else if(.not.present(weight).or.present(frame))then
            call self%report(operation,'Supply a point, offset or weight. Frames apply only to coordinates.')
            return
        end if
        new_weight=current_weight
        if(present(weight))new_weight=weight
        if(.not.ieee_is_finite(new_weight))then
            call self%report(operation,'Enter a positive finite control weight.')
            return
        end if
        if(new_weight<=0.0_rk)then
            call self%report(operation,'Enter a positive finite control weight.')
            return
        end if
        if(group>0)then
            shared%points(:,id)=real(target,c_double)
            if(new_weight/=current_weight)shared%weights(id)= &
                real(topology%scale_control_weight(real(shared%weights(id),rk),current_weight,new_weight),c_double)
            call commit_document_multipatch_controls(native,group,shared,changed,error,issue)
        else
            local%points(:,id)=real(target,c_double)
            local%weights(id)=real(new_weight,c_double)
            call native%patches%commit_controls(item%rank,local,changed,error,patch_id=item%id,diagnostic=issue)
        end if
        call self%report(operation,error,issue)
    end subroutine access_control

end submodule forcad_studio_document_geometry
