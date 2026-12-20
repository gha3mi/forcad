module forcad_test_fields
    use, intrinsic :: iso_fortran_env, only: int32
    use forcad_kinds, only: rk
    use forcad_parameters, only: sample_field, name_index, expression, compile_expression
    use fordebug, only: debug
    use forunittest, only: unit_tests
    implicit none
    private
    public :: run_field_tests

contains

    subroutine run_field_tests(ut,ti)
        type(unit_tests),intent(inout) :: ut
        integer,intent(inout) :: ti
        integer(int32),parameter :: low=int(z'898989',int32),high=int(z'e1e1e1',int32),mid=int(z'bcbcbc',int32)
        integer(int32) :: pixels(2,2),tile(8,4),other(8,4),wide(1025,1)
        type(debug) :: issue
        type(name_index) :: names
        type(expression) :: formula
        integer,allocatable :: refs(:)
        character(:),allocatable :: error
        integer :: id
        logical :: ok

        call sample_field('U',pixels,error,issue)
        call ut%test(ti)%check(name='U samples linear intensities at texel centers in every row',group='forcad_parameters', &
            res=len(error)==0.and.issue%ok.and.all(pixels(1,:)==low).and.all(pixels(2,:)==high),expected=.true.)
        ti=ti+1

        call sample_field('v',pixels,error)
        call ut%test(ti)%check(name='The first image row samples high V',group='forcad_parameters', &
            res=len(error)==0.and.all(pixels(:,1)==high).and.all(pixels(:,2)==low),expected=.true.)
        ti=ti+1

        call sample_field('mix(1 cm * u, 10 mm * v, 0.5) / 10 mm',pixels,error)
        call ut%test(ti)%check(name='Mix interpolates compatible quantities before conversion to sRGB',group='forcad_parameters', &
            res=len(error)==0.and.all(pixels==reshape([mid,high,low,mid],[2,2])),expected=.true.)
        ti=ti+1

        call sample_field('frac(2*u-1)',tile,error)
        ok=len(error)==0.and.all(tile(1:4,:)==tile(5:8,:)).and.tile(1,1)<tile(4,1)
        call ut%test(ti)%check(name='Negative tile coordinates repeat in the positive direction',group='forcad_parameters', &
            res=ok,expected=.true.)
        ti=ti+1

        call sample_field('noise(5*u, 2*v-1)',tile,error)
        ok=len(error)==0.and.minval(tile)<maxval(tile).and.minval(tile)>=0.and.maxval(tile)<=16777215
        call sample_field('NOISE(5*U, 2*V-1)',other,error)
        call ut%test(ti)%check(name='Smooth field noise is reproducible and independent of case',group='forcad_parameters', &
            res=ok.and.len(error)==0.and.all(tile==other),expected=.true.)
        ti=ti+1

        call sample_field('sin(90 deg) / 2',tile,error)
        call ut%test(ti)%check(name='A constant field uses the same angle units as design expressions',group='forcad_parameters', &
            res=len(error)==0.and.all(tile==mid),expected=.true.)
        ti=ti+1

        call sample_field('private_name + u',pixels,error,issue)
        call ut%test(ti)%check(name='A field cannot read unknown names and diagnostics omit the source',group='forcad_parameters', &
            res=len(error)>0.and.issue%get_code()==1608.and.index(issue%get_message(),'private_name')==0,expected=.true.)
        ti=ti+1

        call sample_field('frac(u*1 mm)',pixels,error,issue)
        ok=issue%get_code()==1614
        call sample_field('noise(1 mm,1 mm)',pixels,error,issue)
        ok=ok.and.issue%get_code()==1614
        call sample_field('u*1 cm',pixels,error,issue)
        call ut%test(ti)%check(name='Coordinates and the final intensity must be dimensionless',group='forcad_parameters', &
            res=ok.and.issue%get_code()==1614.and.issue%get_location()=='sample_field',expected=.true.)
        ti=ti+1

        call sample_field('mix(u,v)',pixels,error,issue)
        ok=issue%get_code()==1606
        call sample_field('mix(u,v,1.1)',pixels,error,issue)
        call ut%test(ti)%check(name='Mix requires a third argument in the unit interval',group='forcad_parameters', &
            res=ok.and.issue%get_code()==1619,expected=.true.)
        ti=ti+1

        call sample_field('u+v',pixels,error,issue)
        ok=issue%get_code()==1619.and.issue%get_category()=='design'
        call sample_field('-u',pixels,error,issue)
        call ut%test(ti)%check(name='Out-of-range intensities fail instead of clipping',group='forcad_parameters', &
            res=ok.and.issue%get_code()==1619.and.len_trim(issue%get_suggestion())>0,expected=.true.)
        ti=ti+1

        call sample_field('0 / (0.75-u)',pixels,error,issue)
        call ut%test(ti)%check(name='Division by zero after the first texel reports the arithmetic error', &
            group='forcad_parameters',res=len(error)>0.and.issue%get_code()==1615,expected=.true.)
        ti=ti+1

        call sample_field(repeat(' ',256)//'u',pixels,error,issue)
        call ut%test(ti)%check(name='Field source length is bounded before parsing',group='forcad_parameters', &
            res=issue%get_code()==1602,expected=.true.)
        ti=ti+1

        call sample_field('u',wide,error,issue)
        ok=issue%get_code()==1619
        call sample_field('u',wide(:0,:),error,issue)
        call ut%test(ti)%check(name='An empty or oversized field is rejected',group='forcad_parameters', &
            res=ok.and.issue%get_code()==1619,expected=.true.)
        ti=ti+1

        call names%insert('mix',id)
        call compile_expression('mix',names,1.0_rk,formula,refs,error)
        ok=len(error)==0
        if(ok)ok=size(refs)==1.and.all(refs==id)
        call compile_expression('mix(0,1,0.5)',names,1.0_rk,formula,refs,error,issue)
        call ut%test(ti)%check(name='Field extensions leave design names and grammar unchanged',group='forcad_parameters', &
            res=ok.and.issue%get_code()==1605,expected=.true.)
        ti=ti+1
    end subroutine run_field_tests

end module forcad_test_fields
