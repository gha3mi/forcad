module forcad_studio_mcp_selection
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
    use qt, only: QJsonArray, QJsonObject, QJsonValue_Array, QJsonValue_Double, QJsonValue_Object, QJsonValue_String
    use forcad_studio_mcp_arguments, only: bounded_integer, only_fields
    use forcad_studio_mcp_inspection, only: describe_selection, patch_kind, revision_text
    use forcad_studio_selection, only: selection_target_t, selection_replace, selection_add, selection_toggle
    use forcad_studio_canvas_input, only: change_shared_selection, picking_shared_controls
    use forcad_studio_state, only: studio_t, dp, area_box, area_lasso
    use forcad_studio_ui, only: apply_workspace_selection_batch, select_targets, selection_target_available
    use forcad_studio_viewport_selection, only: collect_viewport_region
    implicit none(type, external)
    private
    public :: set_selection, select_region, read_target

contains

    subroutine set_selection(s,args,result,error)
        type(studio_t), intent(inout), target :: s
        type(QJsonObject), intent(in) :: args
        type(QJsonObject), intent(inout) :: result
        character(:), allocatable, intent(out) :: error
        type(selection_target_t), allocatable :: targets(:)
        type(QJsonArray) :: entries
        type(QJsonObject) :: entry
        integer :: i,mode
        logical :: valid

        error='Supply items and an optional selection mode: replace, add, or toggle.'
        if(.not.only_fields(args,'|items|mode|'))return
        mode=read_mode(args)
        if(mode<0.or.args%valueType('items')/=QJsonValue_Array)return
        entries=args%arrayValue('items')
        allocate(targets(entries%size()))
        do i=1,size(targets)
            valid=entries%typeAt(i-1)==QJsonValue_Object
            if(valid)then
                entry=entries%objectAt(i-1)
                valid=parse_target(s,entry,targets(i))
                call entry%delete()
            end if
            if(valid)cycle
            call entries%delete()
            error='A selection item identifies an unavailable object or subfeature. Read the scene before selecting.'
            return
        end do
        call entries%delete()
        call select_targets(s,targets,mode,error)
        if(len(error)==0)call describe_selection(s,result)
    end subroutine set_selection

    logical function read_target(s,entry,target) result(valid)
        type(studio_t), intent(in) :: s
        type(QJsonObject), intent(in) :: entry
        type(selection_target_t), intent(out) :: target
        valid = parse_target(s, entry, target)
        if (valid) valid = selection_target_available(s, target)
    end function read_target

    logical function parse_target(s,entry,target) result(valid)
        type(studio_t), intent(in) :: s
        type(QJsonObject), intent(in) :: entry
        type(selection_target_t), intent(out) :: target
        character(:), allocatable :: kind,feature
        integer :: id,rank,item,part,face

        valid=.false.
        if(.not.only_fields(entry,'|kind|id|feature|index|part|face|mesh_revision|'))return
        id=bounded_integer(entry,'id',1,huge(1))
        if(id<1)return
        kind=entry%stringValue('kind')
        feature=entry%stringValue('feature')
        if(entry%contains('feature').and.len(feature)==0)return
        item=bounded_integer(entry,'index',1,huge(1),fallback=0)
        part=bounded_integer(entry,'part',1,huge(1),fallback=0)
        face=bounded_integer(entry,'face',0,6,fallback=0)
        if(min(item,part,face)<0)return
        if(entry%contains('face').and.(kind/='mesh'.or.feature/='cell'))return
        if(entry%contains('mesh_revision'))then
            if(kind/='mesh'.or.id>s%document%mesh_count())return
            if(entry%stringValue('mesh_revision')/=revision_text(s%document%meshes(id)%content_revision))return
        end if
        if(len(feature)==0.and.(item>0.or.part>0))return
        select case(kind)
        case('assembly')
            if (part > 0) return
            if (len(feature) > 0 .and. (feature /= 'control' .or. item < 1)) return
            if (item>0) then
                call target%shared_control(id,item)
            else
                call target%multipatch(id)
            end if
        case('mesh')
            if (len(feature) > 0 .and. (feature /= 'cell' .or. min(item, part) < 1)) return
            if (item>0) then
                call target%cell(id,part,item,face)
            else
                call target%mesh(id)
            end if
        case default
            rank = patch_kind(kind)
            if (rank == 0 .or. part > 0) return
            if (len(feature) > 0 .and. item < 1) return
            select case(feature)
            case('')
                call target%patch(rank,id)
            case('control')
                call target%control(rank,id,item)
            case('face')
                call target%face(rank,id,item)
            case('edge')
                call target%edge(rank,id,item)
            case('vertex')
                call target%vertex(rank,id,item)
            case default
                return
            end select
        end select
        valid = target%id>0
    end function parse_target

    subroutine select_region(s,args,result,error)
        type(studio_t), intent(inout), target :: s
        type(QJsonObject), intent(in) :: args
        type(QJsonObject), intent(inout) :: result
        character(:), allocatable, intent(out) :: error
        type(selection_target_t), allocatable :: targets(:)
        type(QJsonArray) :: entries,row
        real(dp), allocatable :: points(:,:)
        integer :: i,mode,tool,count
        logical :: valid

        error='Supply box or lasso with canvas-relative pixel points and an optional selection mode.'
        if(.not.only_fields(args,'|shape|points|mode|'))return
        mode=read_mode(args)
        if(mode<0.or.args%valueType('points')/=QJsonValue_Array)return
        select case(args%stringValue('shape'))
        case('box'); tool=area_box
        case('lasso'); tool=area_lasso
        case default; return
        end select
        entries=args%arrayValue('points')
        count=entries%size()
        if((tool==area_box.and.count/=2).or.(tool==area_lasso.and.count<3))then
            call entries%delete()
            error='Box needs two diagonal points. Lasso needs at least three points.'
            return
        end if
        allocate(points(2,count))
        do i=1,count
            valid=entries%typeAt(i-1)==QJsonValue_Array
            if(valid)then
                row=entries%arrayAt(i-1)
                valid=row%size()==2.and.row%typeAt(0)==QJsonValue_Double.and.row%typeAt(1)==QJsonValue_Double
                if(valid)points(:,i)=row%toDoubles()
                call row%delete()
            end if
            if(.not.valid)exit
            valid=all(ieee_is_finite(points(:,i))).and.all(points(:,i)>=0.0_dp).and. &
                all(points(:,i)<=real([s%surface%width(),s%surface%height()],dp))
            if(.not.valid)exit
        end do
        call entries%delete()
        if(.not.valid)then
            error='Each region point must be an XY position inside the canvas.'
            return
        end if
        if(tool==area_box.and.any(abs(points(:,2)-points(:,1))<1.0_dp))then
            error='A selection box must span at least one pixel on both axes.'
            return
        end if
        call collect_viewport_region(s,points,tool,targets)
        if(picking_shared_controls(s))then
            call change_shared_selection(s,targets%item,mode)
        else
            call apply_workspace_selection_batch(s,targets,mode)
        end if
        call describe_selection(s,result)
        error=''
    end subroutine select_region

    integer function read_mode(args) result(mode)
        type(QJsonObject), intent(in) :: args

        mode=-1
        if(args%contains('mode').and.args%valueType('mode')/=QJsonValue_String)return
        select case(args%stringValue('mode','replace'))
        case('replace'); mode=selection_replace
        case('add'); mode=selection_add
        case('toggle'); mode=selection_toggle
        case default; mode=-1
        end select
    end function read_mode

end module forcad_studio_mcp_selection
