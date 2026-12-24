module forcad_test_fields
    use, intrinsic :: iso_fortran_env, only: int32
    use forcad_kinds, only: rk
    use forcad_parameters, only: sample_field, field_input, field_references, rewrite_field, valid_field_name, &
        name_index, expression, compile_expression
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

        call field_dependencies(ut,ti)
        call volume_fields(ut,ti)
    end subroutine run_field_tests

    subroutine field_dependencies(ut,ti)
        use, intrinsic :: ieee_arithmetic, only: ieee_value,ieee_quiet_nan
        type(unit_tests),intent(inout) :: ut
        integer,intent(inout) :: ti
        integer(int32) :: tile(8,4),other(8,4)
        type(field_input) :: inputs(3),missing(1)
        type(debug) :: issue
        integer,allocatable :: used(:)
        character(:),allocatable :: error,text
        logical :: ok

        inputs(1)=field_input('Mix',0.25_rk)
        inputs(2)=field_input('Unused',123.0_rk)
        inputs(3)=field_input('Pitch',2.0_rk)
        call sample_field('mix(frac(PITCH * u), v, (Mix + mix) / 2)',tile,error,inputs=inputs,used=used)
        ok=len(error)==0.and.allocated(used)
        if(ok)ok=size(used)==2
        if(ok)ok=all(used==[3,1])
        call field_references('PITCH / 0 + v * mix + Pitch',inputs,used,error)
        ok=ok.and.len(error)==0.and.allocated(used)
        if(ok)ok=size(used)==2
        if(ok)ok=all(used==[3,1])
        call sample_field('mix(frac(2*u), v, 0.25)',other,error)
        call ut%test(ti)%check(name='Named inputs match literals and report unique dependencies in first-use order', &
            group='forcad_parameters',res=ok.and.len(error)==0.and.all(tile==other),expected=.true.)
        ti=ti+1

        call sample_field('Mix',tile,error,inputs=inputs,used=used)
        ok=len(error)==0.and.all(tile==int(z'898989',int32))
        if(ok)ok=size(used)==1.and.all(used==1)
        call sample_field('u + v * 0',tile,error,used=used)
        call ut%test(ti)%check(name='A constant input uses one sample and coordinate-only expressions return no links', &
            group='forcad_parameters',res=ok.and.len(error)==0.and.size(used)==0,expected=.true.)
        ti=ti+1

        call sample_field('u',tile,error,issue,missing)
        ok=issue%get_code()==1620.and.valid_field_name('U1').and..not.valid_field_name('not a name')
        missing(1)%name='U'
        call sample_field('u',tile,error,issue,missing)
        call ut%test(ti)%check(name='Field inputs need names distinct from coordinates and pi',group='forcad_parameters', &
            res=ok.and.issue%get_code()==1620.and..not.valid_field_name('v').and..not.valid_field_name('PI'),expected=.true.)
        ti=ti+1

        inputs(2)%name='mix'
        call sample_field('Mix',tile,error,issue,inputs)
        call ut%test(ti)%check(name='Input names are unique regardless of case',group='forcad_parameters', &
            res=issue%get_code()==1620.and.issue%get_category()=='design',expected=.true.)
        ti=ti+1

        inputs(2)=field_input('Invalid',ieee_value(0.0_rk,ieee_quiet_nan))
        call sample_field('Invalid',tile,error,issue,inputs,used)
        call ut%test(ti)%check(name='Nonfinite inputs fail before sampling or recording dependencies', &
            group='forcad_parameters',res=issue%get_code()==1619.and..not.allocated(used),expected=.true.)
        ti=ti+1

        inputs(2)=field_input('mm',0.5_rk)
        call rewrite_field('Mix ( U, mm * V, MiX * 1 mm / 2 mm )',inputs,[character(8)::'Ratio','Mask','Pitch'],text,error)
        call ut%test(ti)%check(name='Rewriting references preserves function names, coordinates, units and spacing', &
            group='forcad_parameters',res=len(error)==0.and.text=='Mix ( U, Mask * V, Ratio * 1 mm / 2 mm )',expected=.true.)
        ti=ti+1

        inputs(3)%value=-0.5_rk
        call sample_field('mm - Pitch * u',tile,error,inputs=inputs)
        ok=len(error)==0
        call rewrite_field('mm - Pitch * u',inputs,[character(8)::'(0.25)','(0.5)','(-5e-1)'],text,error)
        ok=ok.and.len(error)==0.and.text=='(0.5) - (-5e-1) * u'
        call sample_field(text,other,error)
        call ut%test(ti)%check(name='Freezing inputs reproduces the same tile without the source design', &
            group='forcad_parameters',res=ok.and.len(error)==0.and.all(tile==other),expected=.true.)
        ti=ti+1

        call rewrite_field('Mix',inputs(:1),['(1 mm)'],text,error)
        ok=len(error)>0.and.len(text)==0
        call rewrite_field('Mix',inputs(:1),['(u + 1)'],text,error)
        ok=ok.and.len(error)>0
        call rewrite_field('Mix',inputs(:1),['(1+1)'],text,error)
        call ut%test(ti)%check(name='Freezing accepts only unitless numeric literals',group='forcad_parameters', &
            res=ok.and.len(error)>0.and.len(text)==0,expected=.true.)
        ti=ti+1

        call rewrite_field('Mix',inputs,['A'],text,error)
        ok=len(error)>0
        call rewrite_field('Mix + mm',inputs(:2),['A','a'],text,error)
        ok=ok.and.len(error)>0
        call rewrite_field('Mix',inputs(:1),['V'],text,error)
        call ut%test(ti)%check(name='Rewrites reject missing, duplicate and reserved destinations', &
            group='forcad_parameters',res=ok.and.len(error)>0.and.len(text)==0,expected=.true.)
        ti=ti+1

        call rewrite_field('Mix + Mix',inputs(:1),[repeat('A',127)],text,error,issue)
        call ut%test(ti)%check(name='Renaming a repeated input never truncates an oversized recipe',group='forcad_parameters', &
            res=issue%get_code()==1602.and.len(text)==0,expected=.true.)
        ti=ti+1
    end subroutine field_dependencies

    subroutine volume_fields(ut,ti)
        use, intrinsic :: iso_fortran_env, only: real64
        use forcad_texture, only: grayscale
        type(unit_tests),intent(inout) :: ut
        integer,intent(inout) :: ti
        integer(int32) :: atlas(24,4),other(24,4),corners(12,2),colors(0:7)
        type(field_input) :: inputs(2)
        type(debug) :: issue
        integer,allocatable :: used(:)
        character(:),allocatable :: error,text
        integer :: i
        logical :: ok

        colors=[(grayscale(real(i,real64)/8),i=0,7)]
        call sample_field('(u+2*v+4*w)/8',corners,error,volume=.true.)
        ok=len(error)==0
        if(ok)ok=all(corners(1:12,1)==colors([4,6,5,7,1,5,3,7,2,3,6,7]))
        if(ok)ok=all(corners(1:12,2)==colors([0,2,1,3,0,4,2,6,0,1,4,5]))
        call ut%test(ti)%check(name='UVW faces use ordered VW, WU and UV axes with exact endpoints', &
            group='forcad_parameters',res=ok,expected=.true.)
        ti=ti+1

        call sample_field('(u+2*v+4*w)/8',atlas,error,volume=.true.)
        ok=len(error)==0
        if(ok)ok=all(atlas(4,4:1:-1)==atlas(13:16,4)).and.all(atlas(12,4:1:-1)==atlas(21:24,4)).and. &
            all(atlas(20,4:1:-1)==atlas(5:8,4))
        call ut%test(ti)%check(name='Volume edges agree when their varying coordinate changes image direction', &
            group='forcad_parameters',res=ok,expected=.true.)
        ti=ti+1

        inputs(1)=field_input('W',0.25_rk)
        call sample_field('w',atlas,error,inputs=inputs(:1))
        ok=len(error)==0.and.valid_field_name('w').and..not.valid_field_name('W',volume=.true.)
        if(ok)ok=all(atlas==colors(2))
        call sample_field('W',atlas,error,issue,inputs(:1),volume=.true.)
        call ut%test(ti)%check(name='An existing W parameter remains valid in 2D and is reserved in UVW fields', &
            group='forcad_parameters',res=ok.and.issue%get_code()==1620,expected=.true.)
        ti=ti+1

        inputs(1)=field_input('Other',0.0_rk)
        inputs(2)=field_input('Bands',2.0_rk)
        call field_references('frac(Bands*w)',inputs,used,error,volume=.true.)
        ok=len(error)==0
        if(ok)ok=size(used)==1.and.all(used==2)
        call sample_field('frac(Bands*w)',atlas,error,inputs=inputs,used=used,volume=.true.)
        ok=ok.and.len(error)==0
        if(ok)ok=size(used)==1.and.all(used==2)
        call rewrite_field('frac(Bands*w)',inputs,['(0)','(2)'],text,error,volume=.true.)
        ok=ok.and.len(error)==0.and.text=='frac((2)*w)'
        call sample_field(text,other,error,volume=.true.)
        ok=ok.and.len(error)==0
        if(ok)ok=all(atlas==other)
        call rewrite_field('Bands*w',inputs(2:),['W'],text,error,issue,volume=.true.)
        call ut%test(ti)%check(name='UVW links freeze as numbers and cannot be renamed to W', &
            group='forcad_parameters',res=ok.and.issue%get_code()==1620,expected=.true.)
        ti=ti+1

        call sample_field('w',atlas,error,volume=.true.)
        ok=len(error)==0
        if(ok)ok=all(atlas(1:4,:)==atlas(5:8,:)).and.all(atlas(9:12,:)==atlas(13:16,:)).and. &
            all(atlas(17:20,:)==0).and.all(atlas(21:24,:)==16777215).and.atlas(1,2)>atlas(1,3)
        call sample_field('0.25',other,error,volume=.true.)
        call ut%test(ti)%check(name='Single-axis and constant fields span all six faces', &
            group='forcad_parameters',res=ok.and.len(error)==0.and.all(other==colors(2)),expected=.true.)
        ti=ti+1

        call sample_field('1',atlas(:18,:3),error,issue,volume=.true.)
        ok=issue%get_code()==1619
        call sample_field('1',atlas(:6,:1),error,issue,volume=.true.)
        ok=ok.and.issue%get_code()==1619
        call sample_field('1',atlas(:20,:),error,issue,volume=.true.)
        call ut%test(ti)%check(name='UVW fields require six square power-of-two faces with at least two samples per axis', &
            group='forcad_parameters',res=ok.and.issue%get_code()==1619,expected=.true.)
        ti=ti+1

        call sample_field('0/(1-u)',atlas,error,issue,used=used,volume=.true.)
        call ut%test(ti)%check(name='An invalid UVW boundary fails before releasing field dependencies', &
            group='forcad_parameters',res=issue%get_code()==1615.and..not.allocated(used),expected=.true.)
        ti=ti+1
    end subroutine volume_fields

end module forcad_test_fields
