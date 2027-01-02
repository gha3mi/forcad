module test_core_fields
    use forcad_core, only: diagnostic, rk, field_input, scalar_field, quantity, expression
    use forunittest, only: unit_tests
    implicit none(type, external)
    private
    integer, parameter, public :: fields_checks = 12
    public :: run_fields_tests

contains

    subroutine run_fields_tests(ut,ti)
        type(unit_tests),intent(inout) :: ut
        integer,intent(inout) :: ti
        type(diagnostic) :: issue
        type(scalar_field) :: field
        type(quantity) :: value,row(3)
        type(expression) :: formula,target
        type(field_input) :: inputs(3)
        integer,allocatable :: refs(:)
        character(:),allocatable :: error,text
        integer :: id,completed
        logical :: ok,varies(3)

        call field%evaluate([0.0_rk,0.0_rk,0.0_rk],value,error,issue)
        call ut%test(ti)%check(name='An unprepared scalar field returns a diagnostic',group='core_fields', &
            res=issue%get_code()==1619.and.len(error)>0,expected=.true.)
        ti=ti+1

        call formula%bind('mix',id)
        call formula%compile('mix',1.0_rk,refs,error)
        ok=len(error)==0
        if(ok)ok=size(refs)==1.and.all(refs==id)
        call formula%evaluate([quantity::],value,error,issue)
        ok=ok.and..not.issue%ok
        call formula%evaluate([quantity(3.0_rk)],value,error,issue)
        ok=ok.and.issue%ok.and.value%value==3
        call ut%test(ti)%check(name='A standalone expression checks its value slots before evaluation', &
            group='core_fields',res=ok,expected=.true.)
        ti=ti+1
        call target%bind('pitch',id)
        call formula%remap(target,ok)
        ok=ok.and.formula%text()=='pitch'
        call formula%compile('mix+mix',1.0_rk,refs,error)
        call formula%remap(id,'radius',varies(1))
        ok=ok.and.varies(1).and.formula%text()=='radius+radius'
        call ut%test(ti)%check(name='Batch remaps retain original bindings for the next expression', &
            group='core_fields',res=ok,expected=.true.)
        ti=ti+1
        call formula%compile('mix(0,1,0.5)',1.0_rk,refs,error,issue)
        call ut%test(ti)%check(name='Field extensions leave design names and grammar unchanged',group='core_fields', &
            res=ok.and.issue%get_code()==1605,expected=.true.)
        ti=ti+1

        inputs(1)=field_input('Mix',0.25_rk)
        inputs(3)=field_input('Pitch',2.0_rk)
        inputs(2)=field_input('mm',0.5_rk)
        call field%rewrite('Mix ( U, mm * V, MiX * 1 mm / 2 mm )',inputs,[character(8)::'Ratio','Mask','Pitch'],text,error)
        call ut%test(ti)%check(name='Rewrites keep functions, coordinates, units and spacing', &
            group='core_fields',res=len(error)==0.and.text=='Mix ( U, Mask * V, Ratio * 1 mm / 2 mm )',expected=.true.)
        ti=ti+1

        call field%rewrite('Mix',inputs(:1),['(1 mm)'],text,error)
        ok=len(error)>0.and.len(text)==0
        call field%rewrite('Mix',inputs(:1),['(u + 1)'],text,error)
        ok=ok.and.len(error)>0
        call field%rewrite('Mix',inputs(:1),['(1+1)'],text,error)
        call ut%test(ti)%check(name='Freezing accepts only unitless numeric literals',group='core_fields', &
            res=ok.and.len(error)>0.and.len(text)==0,expected=.true.)
        ti=ti+1

        call field%rewrite('Mix',inputs,['A'],text,error)
        ok=len(error)>0
        call field%rewrite('Mix + mm',inputs(:2),['A','a'],text,error)
        ok=ok.and.len(error)>0
        call field%rewrite('Mix',inputs(:1),['V'],text,error)
        call ut%test(ti)%check(name='Rewrites reject missing, duplicate and reserved destinations', &
            group='core_fields',res=ok.and.len(error)>0.and.len(text)==0,expected=.true.)
        ti=ti+1

        call field%rewrite('Mix + Mix',inputs(:1),[repeat('A',127)],text,error,issue)
        call ut%test(ti)%check(name='Renaming a repeated input never truncates an oversized recipe',group='core_fields', &
            res=issue%get_code()==1602.and.len(text)==0,expected=.true.)
        ti=ti+1

        call field%references('PITCH / 0 + v * mix + Pitch',inputs,refs,error)
        ok=len(error)==0
        if(ok)ok=size(refs)==2
        if(ok)ok=all(refs==[3,1])
        call ut%test(ti)%check(name='Field references keep first-use order without evaluation', &
            group='core_fields',res=ok,expected=.true.)
        ti=ti+1

        call field%prepare('Pitch * u * 1 mm + w * 2 mm',error,issue,inputs,refs,.true.,varies)
        ok=len(error)==0
        if(ok)ok=all(varies.eqv.[.true.,.false.,.true.]).and.size(refs)==1
        if(ok)ok=refs(1)==3
        call field%evaluate([0.5_rk,0.0_rk,1.0_rk],value,error,issue)
        if(ok)ok=issue%ok.and.abs(value%value-0.003_rk)<epsilon(1.0_rk).and.all(value%powers==[1,0])
        call field%evaluate([0.0_rk,1.0_rk,0.25_rk],value,error,issue)
        call ut%test(ti)%check(name='A compiled field retains units across evaluations', &
            group='core_fields',res=ok.and.issue%ok.and.abs(value%value-0.0005_rk)<epsilon(1.0_rk),expected=.true.)
        ti=ti+1

        call field%evaluate_line([0.5_rk,0.0_rk,0.0_rk],3,[1.0_rk,0.0_rk,0.5_rk],row,completed,error,issue)
        ok=issue%ok.and.completed==3
        if(ok)ok=maxval(abs(row%value-[0.003_rk,0.001_rk,0.002_rk]))<epsilon(1.0_rk)
        call ut%test(ti)%check(name='Field lines preserve the caller coordinate order and model units', &
            group='core_fields',res=ok,expected=.true.)
        ti=ti+1

        call field%prepare('1/(1-v)',error,issue)
        call field%evaluate_line([0.0_rk,0.0_rk,0.0_rk],2,[0.0_rk,1.0_rk,0.5_rk],row,completed,error,issue)
        ok=.not.issue%ok.and.completed==1
        if(ok)ok=row(1)%value==1.0_rk
        call field%prepare('u',error,issue)
        call field%evaluate_line([0.0_rk,0.0_rk,0.0_rk],3,[0.0_rk,1.0_rk,0.5_rk],row,completed,error,issue)
        call ut%test(ti)%check(name='Field lines stop at invalid points and reject inactive axes', &
            group='core_fields',res=ok.and.completed==0.and.issue%get_code()==1619,expected=.true.)
        ti=ti+1
    end subroutine run_fields_tests
end module test_core_fields
