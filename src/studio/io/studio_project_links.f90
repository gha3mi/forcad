! A versioned project section preserves explicit recipe sources without saving session-only revision numbers.
module studio_project_links
    use, intrinsic :: iso_fortran_env, only: int64
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
    use studio_forcad, only: rk,extrude_operation,loft_operation,sweep_operation,revolve_operation
    use studio_link_recipe_types, only: linked_recipe_t,section_operation,linked_source_rank, &
        joined_face_operation,matched_loft_operation
    use studio_project_stream, only: remaining_file_units,integer_units
    use studio_selection, only: selection_target_t,selection_patch
    use studio_single_patch, only: studio_patch_catalog,single_patch_count,single_patch_link,single_patch_lineage, &
        single_patch_revision,single_patch_available,stage_catalog_link
    implicit none(type,external)
    private
    public :: count_project_links,write_project_links,read_project_links
contains

    integer function count_project_links(catalog,has_sections,has_extensions,has_live_builds) result(n)
        type(studio_patch_catalog),intent(in) :: catalog
        logical,optional,intent(out) :: has_sections,has_extensions,has_live_builds
        type(linked_recipe_t) :: link
        integer :: rank,id
        n=0
        if(present(has_sections))has_sections=.false.
        if(present(has_extensions))has_extensions=.false.
        if(present(has_live_builds))has_live_builds=.false.
        do rank=1,3
            do id=1,single_patch_count(rank,catalog)
                call single_patch_link(catalog,rank,id,link)
                if(.not.allocated(link%profiles))cycle
                n=n+1
                if(present(has_sections).and.link%operation==section_operation)has_sections=.true.
                if(present(has_extensions).and.link%operation==joined_face_operation)has_extensions=.true.
                if(present(has_live_builds))then
                    if(any(link%operation==[matched_loft_operation,sweep_operation,revolve_operation]))has_live_builds=.true.
                end if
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
        do rank=1,3
            do id=1,single_patch_count(rank,catalog)
                call single_patch_link(catalog,rank,id,link)
                if(.not.allocated(link%profiles))cycle
                write(unit,iostat=status)rank,id,link%operation,link%degree,link%vector,size(link%profiles)
                if(status/=0)return
                if(link%operation==section_operation)then
                    write(unit,iostat=status)link%section_axis,link%section_parameter
                    if(status/=0)return
                else if(link%operation==matched_loft_operation)then
                    write(unit,iostat=status)merge(1,0,link%flip_last)
                    if(status/=0)return
                else if(link%operation==revolve_operation)then
                    write(unit,iostat=status)link%revolve_angle
                    if(status/=0)return
                else if(link%operation==joined_face_operation)then
                    write(unit,iostat=status)link%extension_side
                    if(status/=0)return
                end if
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

    subroutine read_project_links(unit,catalog,status,typed,joined,live_builds)
        integer,intent(in) :: unit
        type(studio_patch_catalog),intent(inout) :: catalog
        integer,intent(out) :: status
        logical,intent(in) :: typed,joined,live_builds
        type(linked_recipe_t) :: recipe
        integer :: i,j,n,rank,id,sources,source_rank,source_id,state,flipped
        read(unit,iostat=status)n
        if(status/=0)return
        status=1
        if(n<1.or.int(n,int64)>remaining_file_units(unit)/(5*integer_units))return
        do i=1,n
            read(unit,iostat=status)rank,id,recipe%operation,recipe%degree,recipe%vector,sources
            if(status/=0)return
            status=1
            if(rank<1.or.rank>3.or..not.single_patch_available(rank,id,catalog))return
            if(sources<1.or.int(sources,int64)>remaining_file_units(unit)/(3*integer_units))return
            if(.not.all(ieee_is_finite(recipe%vector)))return
            recipe%section_axis=0
            recipe%extension_side=0
            recipe%section_parameter=0.0_rk
            recipe%revolve_angle=0.0_rk
            recipe%flip_last=.false.
            select case(recipe%operation)
            case(extrude_operation)
                if(rank<2.or.sources/=1.or..not.any(abs(recipe%vector)>0.0_rk))return
            case(loft_operation)
                if(rank<2.or.sources<2.or.recipe%degree<1.or.recipe%degree>=sources)return


            case(matched_loft_operation)
                if(.not.live_builds.or.rank<2.or.sources<2)return
                read(unit,iostat=status)flipped
                if(status/=0)return
                status=1
                if(flipped<0.or.flipped>1)return
                recipe%flip_last=flipped==1
            case(sweep_operation)
                if(.not.live_builds.or.rank<2.or.sources/=2)return
            case(revolve_operation)
                if(.not.live_builds.or.rank<2.or.sources/=2)return
                read(unit,iostat=status)recipe%revolve_angle
                if(status/=0)return
                status=1
                if(.not.ieee_is_finite(recipe%revolve_angle))return
                if(recipe%revolve_angle==0.0_rk.or.abs(recipe%revolve_angle)>360.0_rk)return
            case(section_operation)
                if(.not.typed.or.rank>2.or.sources/=1)return
                read(unit,iostat=status)recipe%section_axis,recipe%section_parameter
                if(status/=0)return
                status=1
                if(recipe%section_axis<1.or.recipe%section_axis>rank+1)return
                if(.not.ieee_is_finite(recipe%section_parameter))return
            case(joined_face_operation)
                if(.not.joined.or.rank/=3.or.sources/=1.or..not.any(abs(recipe%vector)>0.0_rk))return
                read(unit,iostat=status)recipe%extension_side
                if(status/=0)return
                status=1
                if(recipe%extension_side<1.or.recipe%extension_side>6)return
            case default
                return
            end select
            allocate(recipe%profiles(sources),stat=status)
            if(status/=0)return
            do j=1,sources
                read(unit,iostat=status)source_rank,source_id,state
                if(status/=0)return
                status=1
                if(source_rank/=linked_source_rank(recipe%operation,rank,j).or.source_id<1.or.state<0.or.state>2)return
                if(any(recipe%profiles(:j-1)%target%id==source_id.and.recipe%profiles(:j-1)%target%rank==source_rank))return
                if(state<2.and..not.single_patch_available(source_rank,source_id,catalog))return
                associate(ref=>recipe%profiles(j))
                    ref%target=selection_target_t(selection_patch,source_id,source_rank)
                    if(state==2)ref%lineage=-1_int64
                    if(state/=0)ref%revision=-1_int64
                end associate
            end do
            call stage_catalog_link(catalog,rank,id,recipe,status,check_cycle=typed)
            if(status/=0)return
            deallocate(recipe%profiles)
        end do
    end subroutine read_project_links
end module studio_project_links
