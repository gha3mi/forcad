! Studio owns project editing, interaction and the application lifetime.
! Geometry, transformations and appearance values come from Core and Render.
module forcad_studio
    use forcad_studio_application, only: application
    use forcad_studio_document, only: document => project_document
    use forcad_studio_selection, only: selection => selection_set_t, target => selection_target_t
    use forcad_studio_viewport, only: viewport
    implicit none(type, external)
    private

    public :: application, document, viewport, selection, target
end module forcad_studio
