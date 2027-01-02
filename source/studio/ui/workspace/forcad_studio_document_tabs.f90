module forcad_studio_document_tabs
    use, intrinsic :: iso_c_binding, only: dp=>c_double
    use, intrinsic :: iso_fortran_env, only: int64
    use qt, only: QAction,QShortcut,QTabBar,qt_string
    use forcad_studio_status_bar, only: studio_status_log
    use forcad_studio_document, only: studio_document_t
    use forcad_studio_selection, only: selection_set_t,selection_target_t
    implicit none(type,external)
    private
    public :: studio_document_tabs_t,studio_document_view_t

    ! Transient tab state stays outside the saved project view.
    type :: studio_document_view_t
        type(studio_status_log) :: status_log
        type(selection_set_t) :: selection,isolation
        type(qt_string),allocatable :: isolated_meshes(:)
        real(dp) :: domain(5)=0.0_dp,probe(3)=0.0_dp
        integer :: ribbon=0,rank=2,feature(4)=0
        logical :: mesh_pick=.false.
    end type studio_document_view_t

    type :: studio_document_tab_t
        type(studio_document_t),allocatable :: document
        type(studio_document_view_t), allocatable :: view
    end type studio_document_tab_t

    type :: studio_document_tabs_t
        type(QTabBar) :: bar
        type(QAction) :: copy,paste,close
        type(QShortcut) :: next_shortcut,previous_shortcut
        type(studio_document_tab_t),allocatable :: items(:)
        type(studio_document_t),allocatable :: clipboard
        type(selection_target_t),allocatable :: clipboard_selection(:)
        integer(int64) :: revision=0_int64
        integer :: active=0
        logical :: changing=.false.
    contains
        procedure :: count => tab_count
        procedure :: append => append_tab
        procedure :: remove => remove_tab
    end type studio_document_tabs_t

contains

    pure integer function tab_count(self) result(count)
        class(studio_document_tabs_t), intent(in) :: self

        count = 0
        if (allocated(self%items)) count = size(self%items)
    end function tab_count

    ! Move parked documents and views, including their selections and logs, without copying.
    subroutine resize_tabs(self, size_after, removed)
        class(studio_document_tabs_t), intent(inout) :: self
        integer, intent(in) :: size_after, removed
        type(studio_document_tab_t), allocatable :: items(:)
        integer :: i, j

        allocate(items(size_after))
        j = 0
        do i = 1, self%count()
            if (i == removed) cycle
            j = j + 1
            call move_alloc(self%items(i)%document, items(j)%document)
            call move_alloc(self%items(i)%view, items(j)%view)
        end do
        call move_alloc(items, self%items)
    end subroutine resize_tabs

    subroutine append_tab(self, title)
        class(studio_document_tabs_t), intent(inout) :: self
        character(*), intent(in) :: title
        integer :: index

        index = self%count() + 1
        call resize_tabs(self, index, 0)
        self%changing = .true.
        self%active = index
        call self%bar%addTab(title)
        call self%bar%setCurrentIndex(index-1)
        self%changing = .false.
    end subroutine append_tab

    subroutine remove_tab(self, index)
        class(studio_document_tabs_t), intent(inout) :: self
        integer, intent(in) :: index
        integer :: count

        count = self%count()
        if (index < 1 .or. index > count) return
        call resize_tabs(self, count-1, index)
        if (index == self%active) then
            self%active = 0
        else if (index < self%active) then
            self%active = self%active - 1
        end if
        self%changing = .true.
        call self%bar%removeTab(index-1)
        self%changing = .false.
    end subroutine remove_tab

end module forcad_studio_document_tabs
