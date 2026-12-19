module forcad_test_studio_patch
    use forunittest, only: unit_tests
    use forcad, only: rk
    use qt, only: QJsonObject, QJsonArray
    use studio_mcp_inspection, only: inspect_patch, query_closest_point, describe_probe
    use studio_state, only: studio_t, initialize_state
    use studio_single_patch, only: single_patch_info, single_patch_plot, read_single_patch, read_single_patch_plot, &
        single_patch_controls, read_single_patch_controls, &
        add_single_patch, commit_single_patch_interval, commit_single_patch_knot, set_active_patch
    implicit none
    private
    public :: run_studio_patch_tests

contains

    subroutine run_studio_patch_tests(ut, ti)
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti

        character(14), parameter :: names(3) = [character(14) :: "Fixture curve", "Fixture sheet", "Fixture solid"]
        type(studio_t) :: studio
        type(QJsonObject) :: args,result,axis,point
        type(QJsonArray) :: axes,knots,position
        character(7), parameter :: ranks(3)=[character(7)::"curve","surface","volume"]
        type(single_patch_info) :: before, after
        type(single_patch_plot) :: basis
        type(single_patch_controls) :: controls
        real(rk), parameter :: probe(3) = [0.25_rk, 0.5_rk, 0.75_rk]
        real(rk) :: partition_error
        logical :: changed
        integer :: rank, id, inserted
        character(:), allocatable :: error

        call initialize_state(studio)
        studio%home_active=.false.
        do rank = 1, 3
            call add_single_patch(rank, 1, trim(names(rank)), id, error, catalog=studio%document%patches)
            if (len(error)>0) error stop error
            call set_active_patch(rank, id, studio%document%patches)
            call read_single_patch(rank, probe, rank, before, catalog=studio%document%patches)
            call ut%test(ti)%check(name="New patch can be probed", group="studio_patch", &
                res=before%valid, expected=.true.)
            ti = ti + 1
            call commit_single_patch_interval(rank, rank, 4.0_rk, 2.0_rk, changed, error, catalog=studio%document%patches)
            call ut%test(ti)%check(name="Reversed bounds are rejected", group="studio_patch", &
                res=.not.changed .and. len(error)>0, expected=.true.)
            ti = ti + 1
            call commit_single_patch_interval(rank, rank, 2.0_rk, 4.0_rk, changed, error, catalog=studio%document%patches)
            call ut%test(ti)%check(name="New domain committed", group="studio_patch", &
                res=changed .and. len(error)==0, expected=.true.)
            ti = ti + 1
            call read_single_patch(rank, probe, rank, after, catalog=studio%document%patches)
            call ut%test(ti)%check(name="Normalized probe maps to the new interval", group="studio_patch", &
                res=after%parameters(rank), expected=2.0_rk+2.0_rk*probe(rank), tol=1.0e-12_rk)
            ti = ti + 1
            call ut%test(ti)%check(name="Domain editing preserves the physical point", group="studio_patch", &
                res=after%point, expected=before%point, tol=1.0e-12_rk)
            ti = ti + 1
            call commit_single_patch_knot(rank, rank, 3.0_rk, 1, .false., inserted, error, catalog=studio%document%patches)
            call ut%test(ti)%check(name="One interior knot inserted", group="studio_patch", &
                res=inserted, expected=1)
            ti = ti + 1
            call read_single_patch_plot(rank, probe, rank, .false., basis, catalog=studio%document%patches)
            partition_error = -1.0_rk
            if (basis%valid .and. allocated(basis%values)) partition_error = maxval(abs(sum(basis%values, dim=2)-1.0_rk))
            call ut%test(ti)%check(name="Refined basis forms a partition of unity", group="studio_patch", &
                res=partition_error, expected=0.0_rk, tol=1.0e-12_rk)
            ti = ti + 1
            args=QJsonObject()
            call args%insert('kind',trim(ranks(rank)))
            call args%insert('id',id)
            result=QJsonObject()
            call inspect_patch(studio,args,result,error)
            axes=result%arrayValue('axes')
            axis=axes%objectAt(rank-1)
            call ut%test(ti)%check(name="Assistant summary reads the edited domain without controls or knots", group="studio_patch", &
                res=len(error)==0.and.axis%doubleValue('min')==2.0_rk.and.axis%doubleValue('max')==4.0_rk.and. &
                axis%intValue('knot_count')>0.and..not.axis%contains('knots').and..not.result%contains('controls'),expected=.true.)
            ti = ti + 1
            call axis%delete()
            call axes%delete()
            call result%delete()
            result=QJsonObject()
            call args%insert('detail','knots')
            call args%insert('knot_offset',1)
            call args%insert('knot_limit',1)
            call inspect_patch(studio,args,result,error)
            axes=result%arrayValue('axes')
            axis=axes%objectAt(rank-1)
            knots=axis%arrayValue('knots')
            call ut%test(ti)%check(name="Assistant returns only the requested knot page", group="studio_patch", &
                res=len(error)==0.and.knots%size()==1.and.axis%intValue('next_knot_offset')==2.and..not.result%contains('controls'), &
                expected=.true.)
            ti = ti + 1
            call knots%delete()
            call axis%delete()
            call axes%delete()
            call result%delete()
            result=QJsonObject()
            call args%insert('detail','controls')
            call args%insert('offset',1)
            call args%insert('limit',1)
            call inspect_patch(studio,args,result,error)
            call read_single_patch_controls(rank,controls,id,studio%document%patches)
            axes=result%arrayValue('controls')
            point=axes%objectAt(0)
            position=point%arrayValue('position')
            call ut%test(ti)%check(name="An exact control page matches the native position and weight", group="studio_patch", &
                res=len(error)==0.and.axes%size()==1.and.point%intValue('point')==2.and. &
                all(abs(position%toDoubles()-controls%points(:,2))<1.0e-12_rk).and. &
                abs(point%doubleValue('weight')-controls%weights(2))<1.0e-12_rk,expected=.true.)
            ti = ti + 1
            call position%delete()
            call point%delete()
            call axes%delete()
            call result%delete()
            call args%delete()
            call commit_single_patch_knot(rank, rank, 3.0_rk, 1, .true., inserted, error, catalog=studio%document%patches)
            call ut%test(ti)%check(name="Removable inserted knot", group="studio_patch", &
                res=inserted, expected=1)
            ti = ti + 1
        end do
        call check_assistant_queries(ut,ti)
    end subroutine run_studio_patch_tests

    subroutine check_assistant_queries(ut,ti)
        use, intrinsic :: ieee_arithmetic, only: ieee_value,ieee_quiet_nan
        use fordebug, only: debug
        use studio_construction, only: construct_studio_primitive
        use studio_forcad, only: line_shape,rectangle_shape,box_shape,cylinder_shape
        use studio_single_patch, only: patch_projection,project_single_patch
        type(unit_tests),intent(inout) :: ut
        integer,intent(inout) :: ti
        integer,parameter :: shapes(3)=[line_shape,rectangle_shape,box_shape]
        character(7),parameter :: kinds(3)=[character(7)::'curve','surface','volume']
        character(*),parameter :: axes='UVW'
        real(rk),parameter :: origin(3)=[0.0_rk,0.0_rk,0.0_rk],extent(3)=[2.0_rk,3.0_rk,4.0_rk]
        type(studio_t) :: studio
        type(patch_projection) :: hit
        type(debug) :: issue
        type(QJsonObject) :: args,result,probe,derivatives,reported
        type(QJsonArray) :: values
        real(rk) :: normalized(3),query(3),parameters(3),position(3),partials(3,3)
        integer :: i,kind,id,axis
        logical :: changed,valid
        character(:),allocatable :: error

        call initialize_state(studio)
        studio%home_active=.false.
        do i=1,3
            call construct_studio_primitive(shapes(i),'Query fixture',origin,extent,kind,id,error,catalog=studio%document%patches)
            if(len(error)>0)error stop error
            call commit_single_patch_interval(kind,1,2.0_rk,4.0_rk,changed,error,catalog=studio%document%patches,patch_id=id)
            if(len(error)>0)error stop error
            normalized=[0.25_rk,0.5_rk,0.75_rk]
            partials=0.0_rk
            select case(kind)
            case(1)
                position=extent*normalized(1)
                query=position+[3.0_rk,-2.0_rk,0.0_rk]
                partials(:,1)=extent/2
            case(2)
                position=[extent(1)*normalized(1),extent(2)*normalized(2),0.0_rk]
                query=position+[0.0_rk,0.0_rk,4.0_rk]
                partials(1,1)=extent(1)/2
                partials(2,2)=extent(2)
            case(3)
                normalized(2)=1.0_rk
                position=extent*normalized
                query=position+[0.0_rk,2.0_rk,0.0_rk]
                partials(1,1)=extent(1)/2
                partials(2,2)=extent(2)
                partials(3,3)=extent(3)
            case default
                error stop "Unexpected geometry rank"
            end select
            parameters=normalized
            parameters(1)=2.0_rk+2.0_rk*normalized(1)
            args=QJsonObject()
            call args%insert('kind',trim(kinds(i)))
            call args%insert('id',id)
            if(kind==3)call args%insert('face',4)
            values=QJsonArray()
            call values%appendDoubles(query)
            call args%insert('point',values)
            call values%delete()
            result=QJsonObject()
            call query_closest_point(studio,args,result,error)
            valid=len(error)==0.and.matches(result,'parameters',parameters(:kind)).and.matches(result,'position',position)
            valid=valid.and.abs(result%doubleValue('distance')-norm2(position-query))<1.0e-9_rk
            if(kind==3)valid=valid.and.result%intValue('face')==4
            call ut%test(ti)%check(name='Assistant projects XYZ into the original patch domain',group='studio_patch',res=valid,expected=.true.)
            ti=ti+1
            call args%delete()
            call result%delete()

            call read_single_patch(kind,normalized,kind+1,studio%live_probe,patch_id=id,catalog=studio%document%patches)
            result=QJsonObject()
            call describe_probe(studio,kind,result)
            probe=result%objectValue('probe')
            reported=probe%objectValue('diagnostic')
            valid=.not.probe%boolValue('valid').and.reported%intValue('code')==2090.and.reported%stringValue('severity')=='error'.and. &
                reported%stringValue('category')=='workspace'.and.reported%stringValue('location')=='read_single_patch'.and. &
                len(reported%stringValue('message'))>0.and.len(reported%stringValue('suggestion'))>0
            call reported%delete()
            call probe%delete()
            call result%delete()

            call read_single_patch(kind,normalized,1,studio%live_probe,patch_id=id,catalog=studio%document%patches)
            studio%u=normalized(1)
            studio%v=normalized(2)
            studio%w=normalized(3)
            result=QJsonObject()
            call describe_probe(studio,kind,result)
            probe=result%objectValue('probe')
            derivatives=probe%objectValue('derivatives')
            valid=valid.and.probe%boolValue('valid').and..not.probe%contains('diagnostic').and. &
                derivatives%size()==kind.and.matches(probe,'parameters',parameters(:kind))
            do axis=1,kind
                valid=valid.and.matches(derivatives,axes(axis:axis),partials(:,axis))
            end do
            call ut%test(ti)%check(name='Assistant clears the failed probe and returns derivatives in native parameters',group='studio_patch',res=valid,expected=.true.)
            ti=ti+1
            call derivatives%delete()
            call probe%delete()
            call result%delete()
        end do

        query=[ieee_value(0.0_rk,ieee_quiet_nan),1.5_rk,2.0_rk]
        call project_single_patch(kind,id,0,query,studio%document%patches,hit,error,diagnostic=issue)
        valid=issue%has_error().and.issue%get_code()==1307.and.issue%get_location()=='nearest_point2'.and. &
            issue%get_category()=='analysis'.and.issue%get_message()==error.and. &
            issue%get_suggestion()=='Use only finite coordinates for the query point.'
        call project_single_patch(kind,id,0,[0.1_rk,1.5_rk,2.0_rk],studio%document%patches,hit,error,diagnostic=issue)
        valid=valid.and.issue%ok.and.len(error)==0.and.hit%face==1.and.abs(hit%distance-0.1_rk)<1.0e-9_rk
        call ut%test(ti)%check(name='An interior query projects onto the nearest volume face',group='studio_patch',res=valid,expected=.true.)
        ti=ti+1
        call construct_studio_primitive(cylinder_shape,'Cylinder',origin,[2.0_rk,4.0_rk,0.0_rk],kind,id,error,catalog=studio%document%patches)
        if(len(error)>0)error stop error
        call project_single_patch(kind,id,0,[4.0_rk,3.0_rk,1.0_rk],studio%document%patches,hit,error)
        valid=len(error)==0.and.norm2(hit%position-[1.6_rk,1.2_rk,1.0_rk])<2.0e-8_rk
        call ut%test(ti)%check(name='An off-axis closest point on a rational cylinder converges',group='studio_patch',res=valid,expected=.true.)
        ti=ti+1
    contains
        logical function matches(item,key,expected)
            type(QJsonObject),intent(in) :: item
            character(*),intent(in) :: key
            real(rk),intent(in) :: expected(:)
            type(QJsonArray) :: vector
            vector=item%arrayValue(key)
            matches=vector%size()==size(expected)
            if(matches)matches=all(abs(vector%toDoubles()-expected)<1.0e-9_rk)
            call vector%delete()
        end function matches
    end subroutine check_assistant_queries

end module forcad_test_studio_patch
