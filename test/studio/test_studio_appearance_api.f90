module test_studio_appearance_api
    use test_studio_checks, only: check_result
    use, intrinsic :: iso_fortran_env, only: int64
    use forunittest, only: unit_tests
    implicit none(type, external)
    private
    integer, parameter, public :: appearance_api_checks = 25
    character(*), parameter :: check_group = 'studio_appearance_api'
    public :: run_appearance_api_tests

contains

    subroutine run_appearance_api_tests(ut,ti)
        use forcad_core, only: rk, surface, connection_t => connection
        use forcad_render, only: material, light_t => light, environment_t => environment
        use forcad_studio, only: document_t => document, target_t => target, selection_t => selection
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        type(document_t), target :: project
        type(surface) :: panel
        type(target_t) :: first,second,group,control
        type(selection_t) :: members
        type(connection_t) :: seam(1)
        type(material) :: paint
        type(light_t) :: key
        type(environment_t) :: sky
        integer(int64) :: before
        logical :: correct,geometric
        integer :: order

        call project%initialize()
        call panel%rectangle([1.0_rk,1.0_rk],[2,2])
        call project%add(panel,first,'Left')
        call panel%transform(offset=[1.0_rk,0.0_rk,0.0_rk])
        call project%add(panel,second,'Right')
        call members%add([first,second])
        before=project%revision()
        call seam(1)%define(1,2,3,1)
        call project%join(members,group,'Panels',seam)
        correct=project%err%has_error()
        correct=correct.and.project%revision()==before
        call check_result(ut, ti, check_group, 'Invalid Core connection leaves the document unchanged',correct)

        call seam(1)%define(1,2,2,1,continuity=0)
        call project%join(members,group,'Panels',seam)
        correct=project%err%ok
        if(correct)correct=project%validate(group)
        order=project%continuity(group,1,geometric)
        call check_result(ut, ti, check_group, &
            'Join maps Core member indices to document targets',correct.and.order==0.and..not.geometric.and.project%err%ok)

        call control%shared_control(group%id,1)
        correct=project%exists(control)
        call control%shared_control(group%id,7)
        call check_result(ut, ti, check_group, 'Joined panels have six unique controls',correct.and..not.project%exists(control))
        call project%disconnect(group,1)
        correct=project%err%ok
        order=project%continuity(group,1)
        correct=correct.and.order==-1.and.project%err%has_error()
        call project%undo()
        order=project%continuity(group,1)
        correct=correct.and.order==0.and.project%err%ok
        call project%redo()
        order=project%continuity(group,1)
        call check_result(ut, ti, check_group, &
            'Disconnect preserves members and participates in Undo and Redo',correct.and.order==-1.and.project%err%has_error())
        call project%undo()

        before=project%revision()
        paint%rgb=[20,60,120]
        paint%metallic=0.25_rk
        paint%clearcoat=0.4_rk
        call project%set_material(group,paint,'Coating')
        correct=project%err%ok
        call project%undo()
        correct=correct.and.project%revision()==before
        call project%redo()
        call check_result(ut, ti, check_group, 'Assigning a Render material to both members is one edit',correct.and.project%err%ok)

        before=project%revision()
        call project%reset_material(first)
        correct=project%err%ok.and.project%revision()/=before
        call project%assign_material(first,'Coating')
        correct=correct.and.project%err%ok
        call project%undo()
        call project%undo()
        call check_result(ut, ti, check_group, &
            'Reset and assign a shared material independently',correct.and.project%revision()==before)
        paint%opacity=-1
        call project%set_material(first,paint,'Coating')
        correct=project%err%has_error()
        correct=correct.and.project%revision()==before
        call check_result(ut, ti, check_group, 'Invalid Render material is atomic',correct)

        call project%set_texture('Coating',field='u+v',pixels=32)
        correct=project%err%has_error()
        call check_result(ut, ti, check_group, &
            'An out-of-range field preserves the material and history',correct.and.project%revision()==before)
        call project%set_texture('Coating',field='mix(u,v,0.5)',pixels=32)
        correct=project%err%ok
        call project%undo()
        correct=correct.and.project%revision()==before
        call project%redo()
        call check_result(ut, ti, check_group, 'Procedural texture uses the project material history',correct.and.project%err%ok)

        before=project%revision()
        call project%set_texture('Coating')
        correct=project%err%has_error().and.project%revision()==before
        call project%remove_texture('Coating')
        correct=correct.and.project%err%ok.and.project%revision()/=before
        call project%undo()
        call check_result(ut, ti, check_group, 'Only an explicit removal clears a texture',correct.and.project%revision()==before)

        key%intensity=2
        call project%set_light('Key',key)
        correct=project%err%ok
        call project%set_light('Key',key)
        call project%undo()
        correct=correct.and.project%revision()==before
        call check_result(ut, ti, check_group, 'An unchanged project light creates no extra edit',correct)

        call project%redo()
        before=project%revision()
        call project%remove_light('Key')
        correct=project%err%ok.and.project%revision()/=before
        call project%undo()
        call check_result(ut, ti, check_group, 'Light removal is one reversible edit',correct.and.project%revision()==before)

        sky%enabled=.true.
        sky%background=.true.
        sky%horizon=1
        call project%set_environment(sky)
        correct=project%err%ok
        correct=correct.and.project%revision()/=before
        call project%undo()
        correct=correct.and.project%revision()==before
        call check_result(ut, ti, check_group, 'The Render environment is reversible',correct)

        call check_library(ut,ti,project,group,first)
        call check_face_materials(ut,ti)
        call check_lighting(ut,ti)
    end subroutine run_appearance_api_tests

    subroutine check_library(ut,ti,project,group,first)
        use forcad_render, only: material, texture_mapping
        use forcad_studio, only: document_t => document, target_t => target
        type(unit_tests),intent(inout) :: ut
        integer,intent(inout) :: ti
        type(document_t),target,intent(inout) :: project
        type(target_t),intent(in) :: group,first
        type(material) :: paint
        type(texture_mapping) :: mapping
        character(:),allocatable :: names(:),channels(:),source,field,name
        integer,allocatable :: ids(:),bindings(:)
        integer :: id,pixels(2)
        integer(int64) :: before
        logical :: correct,mixed

        before=project%revision()
        call project%materials(names,ids)
        call project%material('Coating',paint,id,channels,bindings)
        correct=project%err%ok.and.size(names)==1.and.size(ids)==1
        if(correct)correct=id==ids(1).and.names(1)=='Coating'.and.all(nint(paint%rgb)==[20,60,120]).and. &
            abs(paint%metallic-0.25)<1e-8.and.size(channels)==size(bindings).and.all(bindings==0)
        call check_result(ut,ti,check_group,'Named finish exposes project IDs, channels and parameter links',correct)

        call project%texture('Coating',mapping,source,pixels,field)
        correct=project%err%ok.and.project%revision()==before
        if(correct)correct=source=='field'.and.all(pixels==32).and.field=='mix(u,v,0.5)'.and.mapping%is_valid()
        call check_result(ut,ti,check_group,'Field metadata is available without a project edit',correct)

        call project%rename_material('Coating','Finish')
        correct=project%err%ok
        call project%material(group,paint,name,id,mixed=mixed)
        correct=correct.and.project%err%ok.and..not.mixed.and.name=='Finish'.and.id==ids(1)
        call project%undo()
        call project%material(first,paint,name)
        call check_result(ut,ti,check_group,'A shared rename preserves identity and undoes once', &
            correct.and.project%revision()==before.and.name=='Coating')

        call project%reset_material(first)
        call project%material(group,paint,mixed=mixed)
        correct=project%err%ok.and.mixed
        call project%material(group,paint)
        call check_result(ut,ti,check_group,'Mixed groups require explicit first-member readback',correct.and.project%err%has_error())
    end subroutine check_library

    subroutine check_face_materials(ut,ti)
        use forcad_core, only: volume, rk
        use forcad_render, only: material
        use forcad_studio, only: document_t => document, target_t => target
        type(unit_tests),intent(inout) :: ut
        integer,intent(inout) :: ti
        type(document_t),target :: project
        type(volume) :: block
        type(target_t) :: solid,low,high
        type(material) :: paint
        character(:),allocatable :: name
        integer(int64) :: before
        logical :: inherited,correct

        call project%initialize()
        call block%box([2,3,4]*1.0_rk,[2,2,2])
        call project%add(block,solid,'Solid')
        call low%face(3,solid%id,1)
        call high%face(3,solid%id,2)
        call project%set_material(solid,paint,'Base')
        paint%opacity=0.5_rk
        paint%roughness=0.333_rk
        call project%set_material(low,paint,'Contrast')
        correct=project%err%ok
        call project%material(low,paint,name,inherited=inherited)
        correct=correct.and.project%err%ok.and.name=='Contrast'.and..not.inherited
        call check_result(ut,ti,check_group,'Face overrides store byte opacity and integer roughness percent', &
            correct.and.abs(paint%opacity-128.0_rk/255)<1e-8.and.abs(paint%roughness-0.33_rk)<1e-8)
        before=project%revision()
        call project%rename_material('Base','Contrast')
        call check_result(ut,ti,check_group,'Conflicting names leave history untouched', &
            project%err%has_error().and.project%revision()==before)

        call project%reverse(solid,1)
        correct=project%err%ok
        call project%material(high,paint,name,inherited=inherited)
        correct=correct.and.name=='Contrast'.and..not.inherited
        call project%undo()
        call project%material(low,paint,name,inherited=inherited)
        call check_result(ut,ti,check_group,'Reversing U moves one face override and Undo restores it', &
            correct.and.name=='Contrast'.and..not.inherited.and.project%revision()==before)

        call project%reset_material(low)
        call project%material(low,paint,name,inherited=inherited)
        correct=project%err%ok.and.inherited.and.name=='Base'
        call project%assign_material(high,'Contrast')
        call project%material(high,paint,name,inherited=inherited)
        call check_result(ut,ti,check_group,'Reset falls back to the volume and assignment targets one face', &
            correct.and.project%err%ok.and..not.inherited.and.name=='Contrast')
    end subroutine check_face_materials

    subroutine check_lighting(ut,ti)
        use forcad_core, only: frame_t => frame, rk
        use forcad_render, only: light_t => light, light_point, environment_t => environment, render_settings, transfer_srgb
        use forcad_studio, only: document_t => document
        type(unit_tests),intent(inout) :: ut
        integer,intent(inout) :: ti
        type(document_t),target :: project
        type(frame_t) :: tilted
        type(light_t) :: lamp,world
        type(environment_t) :: sky
        type(render_settings) :: display
        character(:),allocatable :: names(:),fields(:),expressions(:)
        integer,allocatable :: ids(:)
        logical,allocatable :: enabled(:)
        integer :: id,reference,image,pixels(2)
        integer(int64) :: before
        logical :: correct

        call project%initialize()
        call tilted%define([10,20,30]*1.0_rk,[1,0,0]*1.0_rk,[0,3,4]*1.0_rk,correct)
        call project%lights(names,ids,enabled)
        correct=correct.and.size(names)==0.and.size(ids)==0.and.size(enabled)==0
        call project%set_light('First',lamp)
        call project%add_frame('Tilted',tilted)
        lamp%kind=light_point
        lamp%position=[2,3,4]
        lamp%visible=.false.
        call project%set_light('Second',lamp,1)
        call project%remove_light('First')
        call project%lights(names,ids,enabled)
        correct=correct.and.size(names)==1
        if(correct)correct=ids(1)==2.and.names(1)=='Second'.and..not.enabled(1)
        call check_result(ut,ti,check_group,'Removing a light preserves other IDs and enablement',correct)

        before=project%revision()
        call project%light('Second',lamp,id,reference,world,fields,expressions)
        correct=project%err%ok.and.id==2
        if(correct)correct=reference==1.and.size(fields)==size(expressions).and.all(expressions=='').and. &
            maxval(abs(world%position-tilted%point_to_world(lamp%position)))<1e-8
        call check_result(ut,ti,check_group,'Local and evaluated light positions are independent',correct)
        call project%light('First',lamp,id)
        call check_result(ut,ti,check_group,'Missing light leaves history unchanged', &
            project%err%has_error().and.id==0.and.project%revision()==before)

        sky%enabled=.true.
        sky%azimuth=0.25_rk
        call project%set_environment(sky)
        before=project%revision()
        call project%environment(sky,image,pixels,fields,expressions)
        correct=project%err%ok.and.image==0.and.all(pixels==0).and.abs(sky%azimuth-0.25_rk)<1e-8
        call project%lighting(display)
        call check_result(ut,ti,check_group,'Sky and project output settings are read independently of capture', &
            correct.and.display%transfer==transfer_srgb.and.project%revision()==before)
    end subroutine check_lighting

end module test_studio_appearance_api
