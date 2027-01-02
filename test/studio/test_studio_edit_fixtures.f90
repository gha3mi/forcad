module test_studio_edit_fixtures
    use test_studio_checks, only: setup_failed
    use forunittest, only: unit_tests
    use forcad_core, only: rk
    use forcad_studio_document, only: studio_document_t
    implicit none(type, external)
    private
    character(*), parameter :: check_group = 'studio_edit_fixtures'

    public :: attach_shared_texture

contains

    subroutine attach_shared_texture(ut, ti, project,a,b)
        use forcad_render, only: texture_mapping_t => texture_mapping, projection_planar
        use forcad_studio_scene, only: refresh_studio_scene,commit_studio_material,commit_studio_texture
        type(unit_tests), intent(inout) :: ut
        integer, intent(inout) :: ti
        character(:), allocatable :: error
        type(studio_document_t),intent(inout) :: project
        integer,intent(in) :: a,b
        logical :: changed

        call refresh_studio_scene(project%scene,project%patches)
        changed=commit_studio_material(project%scene,3,[a,b],catalog=project%patches,action='create',name='Grid',error=error)
        if (setup_failed(ut, ti, check_group, error, changed)) return
        changed=commit_studio_texture(project%scene,project%patches,'Grid',error,field='u',anchor=[3,b], &
            mapping=texture_mapping_t(projection=projection_planar,patch_local=.true.,scale=[0.125_rk,0.5_rk]))
        if (setup_failed(ut, ti, check_group, error, changed)) return
    end subroutine attach_shared_texture

end module test_studio_edit_fixtures
