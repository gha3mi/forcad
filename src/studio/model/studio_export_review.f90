! Explain what each writer will include; never sample, rebuild, or write a file here.
module studio_export_review
    use studio_document, only: studio_document_t,document_mesh_count,document_mesh_freshness, &
        mesh_no_data,mesh_current,mesh_freshness_label,mesh_freshness_hint
    use studio_multipatch_collection, only: count_multipatches,multipatch_validation_current
    use studio_single_patch, only: single_patch_name
    use studio_scene, only: project_patch_exists
    use studio_units, only: unitless,unit_symbol
    use studio_presentation_text, only: integer_text,without_nul
    implicit none(type,external)
    private
    public :: export_review,describe_export,export_review_text
    public :: review_iges,review_geometry_vtk,review_mesh_vtk,review_fortran

    integer,parameter :: review_iges=1,review_geometry_vtk=2,review_mesh_vtk=3,review_fortran=4

    type :: export_review
        logical :: ready=.false.
        integer :: stale_meshes=0
        character(:),allocatable :: format,scope,units,contents,omissions,warning
    end type export_review

contains

    subroutine describe_export(document,format,kind,patch,assembly,mesh,review)
        type(studio_document_t),intent(in) :: document
        integer,intent(in) :: format,kind,patch,assembly,mesh
        type(export_review),intent(out) :: review
        integer :: i,state
        character(:),allocatable :: unit

        unit='unitless'
        if(document%model_unit/=unitless)unit=unit_symbol(document%model_unit)
        review%format=''
        review%scope=''
        review%units='Model coordinates: '//unit//'.'
        review%contents=''
        review%omissions=''
        review%warning=''
        select case(format)
        case(review_iges,review_geometry_vtk)
            if(format==review_iges)then
                review%format='IGES geometry'
                review%contents='Native spline geometry for one curve or surface.'
                if(document%model_unit==unitless)then
                    review%units=review%units//' IGES marks the unit UNSPECIFIED; coordinates are unchanged.'
                else
                    review%units=review%units//' Writes the model unit in IGES.'
                end if
                if(assembly>0.or.kind==3)then
                    review%warning='Use geometry VTK for a volume or multipatch.'
                    return
                end if
            else
                review%format='Geometry VTK'
                review%contents='A sampled representation of the selected geometry, not a generated mesh.'
                review%units=review%units//' This VTK export does not write a length unit.'
            end if
            review%omissions='Studio construction links, mesh records, boundary labels and edit history.'
            if(assembly>0)then
                if(assembly>count_multipatches(document%multipatches))then
                    review%warning='Select an available multipatch.'
                    return
                end if
                associate(item=>document%multipatches%groups(assembly))
                    if(allocated(item%definition%name))review%scope=without_nul(item%definition%name)
                    if(.not.allocated(item%definition%members))then
                        review%warning='This multipatch has no available members.'
                        return
                    end if
                    review%scope=review%scope//' ('//integer_text(size(item%definition%members))//' patches)'
                    review%contents=review%contents//' Only this multipatch is included.'
                end associate
                review%warning=assembly_export_issue(document,assembly)
                if(len(review%warning)>0)return
            else
                if(kind<1.or.kind>3)then
                    review%warning='Select a patch to export.'
                    return
                end if
                if(.not.project_patch_exists(document%show_templates,kind,patch,document%patches))then
                    review%warning='Select an available patch.'
                    return
                end if
                review%scope=without_nul(single_patch_name(kind,patch,document%patches))
            end if
        case(review_mesh_vtk)
            review%format='Generated mesh VTK'
            review%units=review%units//' This VTK export does not write a length unit.'
            review%omissions='Native spline geometry, construction links, Studio boundary labels and edit history.'
            if(mesh<1.or.mesh>document_mesh_count(document))then
                review%warning='Select a generated mesh.'
                return
            end if
            associate(item=>document%meshes(mesh))
                if(allocated(item%name))review%scope=without_nul(item%name)
                state=document_mesh_freshness(document,mesh)
                if(state/=mesh_current.or.item%elements==0)then
                    if(state==mesh_current)state=mesh_no_data
                    review%warning=mesh_freshness_label(state)//': '//mesh_freshness_hint(state)
                    return
                end if
                review%contents='Current mesh: '//integer_text(item%elements)//' cells.'
                if(allocated(item%connected_cells))review%contents=review%contents//' Includes stored shared connectivity.'
            end associate
        case(review_fortran)
            review%format='Fortran source'
            review%scope='Whole project'
            review%contents='A standalone ForCAD rebuild program for geometry, multipatches and meshes.'// &
                ' Current meshes are written as rebuild recipes.'
            review%omissions='Studio construction links, viewport appearance and edit history.'
            do i=1,count_multipatches(document%multipatches)
                review%warning=assembly_export_issue(document,i)
                if(len(review%warning)>0)return
            end do
            do i=1,document_mesh_count(document)
                if(document_mesh_freshness(document,i)/=mesh_current)review%stale_meshes=review%stale_meshes+1
            end do
            if(review%stale_meshes>0)review%warning=integer_text(review%stale_meshes)// &
                ' out-of-date mesh(es) will be written as stored snapshots, not regenerated.'
        case default
            review%warning='Choose an export format.'
            return
        end select
        review%ready=.true.
    end subroutine describe_export

    function assembly_export_issue(document,id) result(issue)
        type(studio_document_t), intent(in) :: document
        integer,intent(in) :: id
        character(:),allocatable :: issue

        issue='Validate the multipatch, then review export again.'
        if(.not.multipatch_validation_current(document%multipatches,id,document%patches))return
        associate(group=>document%multipatches%groups(id))
            if(.not.group%validation%valid)then
                issue='Resolve the multipatch interfaces before exporting.'
                if(allocated(group%validation%message))issue=issue//' '//without_nul(group%validation%message)
                return
            end if
            if(.not.allocated(group%native))return
        end associate
        issue=''
    end function assembly_export_issue

    function export_review_text(review) result(text)
        type(export_review),intent(in) :: review
        character(:),allocatable :: text
        character,parameter :: lf=new_line('a')

        text='Format: '//review%format//lf//'Scope: '//review%scope//lf//lf//review%units//lf// &
            review%contents//lf//lf//'Not included: '//review%omissions
        if(len(review%warning)>0)text=text//lf//lf//review%warning
    end function export_review_text
end module studio_export_review
