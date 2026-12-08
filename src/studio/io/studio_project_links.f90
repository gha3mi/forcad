! A versioned project section preserves explicit recipe sources without saving session-only revision numbers.
module studio_project_links
    use, intrinsic :: iso_fortran_env, only: int64
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
    use studio_forcad, only: rk,extrude_operation,loft_operation
    use studio_link_recipe_types, only: linked_recipe_t
    use studio_project_stream, only: remaining_file_units,integer_units
    use studio_selection, only: selection_target_t,selection_patch
    use studio_single_patch, only: studio_patch_catalog,single_patch_count,single_patch_link,single_patch_lineage, &
        single_patch_revision,single_patch_available,stage_catalog_link
    implicit none(type,external)
    private
    public :: count_project_links,write_project_links,read_project_links
contains

    integer function count_project_links(catalog) result(n)
        type(studio_patch_catalog),intent(in) :: catalog
        type(linked_recipe_t) :: link
        integer :: rank,id
        n=0
        do rank=2,3
            do id=1,single_patch_count(rank,catalog)
                call single_patch_link(catalog,rank,id,link)
                if(allocated(link%profiles))n=n+1
            end do
        end do
    end function count_project_links

    subroutine write_project_links(unit,catalog,n,status)
        integer,intent(in) :: unit,n
        type(studio_patch_catalog),intent(in) :: catalog
        integer,intent(out) :: status
        type(linked_recipe_t) :: link
        integer :: rank,id,i,state,source_rank,source_id
        integer(int64) :: lineage
        write(unit,iostat=status)n
        if(status/=0)return
        do rank=2,3
            do id=1,single_patch_count(rank,catalog)
                call single_patch_link(catalog,rank,id,link)
                if(.not.allocated(link%profiles))cycle
                write(unit,iostat=status)rank,id,link%operation,link%degree,link%vector,size(link%profiles)
                if(status/=0)return
                do i=1,size(link%profiles)
                    associate(ref=>link%profiles(i))
                        source_rank=ref%target%rank
                        source_id=ref%target%id
                        lineage=single_patch_lineage(catalog,source_rank,source_id)
                        state=2
                        if(lineage>0_int64.and.lineage==ref%lineage)then
                            state=0
                            if(single_patch_revision(source_rank,source_id,catalog)/=ref%revision)state=1
                        end if
                        write(unit,iostat=status)source_rank,source_id,state
                        if(status/=0)return
                    end associate
                end do
            end do
        end do
    end subroutine write_project_links

    subroutine read_project_links(unit,catalog,status)
        integer,intent(in) :: unit
        type(studio_patch_catalog),intent(inout) :: catalog
        integer,intent(out) :: status
        type(linked_recipe_t) :: recipe
        integer :: i,j,n,rank,id,sources,source_rank,source_id,state
        read(unit,iostat=status)n
        if(status/=0)return
        status=1
        if(n<1.or.int(n,int64)>remaining_file_units(unit)/(5*integer_units))return
        do i=1,n
            read(unit,iostat=status)rank,id,recipe%operation,recipe%degree,recipe%vector,sources
            if(status/=0)return
            status=1
            if(rank<2.or.rank>3.or..not.single_patch_available(rank,id,catalog))return
            if(sources<1.or.int(sources,int64)>remaining_file_units(unit)/(3*integer_units))return
            if(.not.all(ieee_is_finite(recipe%vector)))return
            select case(recipe%operation)
            case(extrude_operation)
                if(sources/=1.or..not.any(abs(recipe%vector)>0.0_rk))return
            case(loft_operation)
                if(sources<2.or.recipe%degree<1.or.recipe%degree>=sources)return
            case default
                return
            end select
            allocate(recipe%profiles(sources),stat=status)
            if(status/=0)return
            do j=1,sources
                read(unit,iostat=status)source_rank,source_id,state
                if(status/=0)return
                status=1
                if(source_rank/=rank-1.or.source_id<1.or.state<0.or.state>2)return
                if(any(recipe%profiles(:j-1)%target%id==source_id))return
                if(state<2.and..not.single_patch_available(source_rank,source_id,catalog))return
                associate(ref=>recipe%profiles(j))
                    ref%target=selection_target_t(selection_patch,source_id,source_rank)
                    if(state==2)ref%lineage=-1_int64
                    if(state/=0)ref%revision=-1_int64
                end associate
            end do
            call stage_catalog_link(catalog,rank,id,recipe,status)
            if(status/=0)return
            deallocate(recipe%profiles)
        end do
    end subroutine read_project_links
end module studio_project_links
