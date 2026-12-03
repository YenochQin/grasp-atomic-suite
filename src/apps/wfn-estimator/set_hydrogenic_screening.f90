! Set effective-charge screening constants for hydrogenic orbital estimates.
module set_hydrogenic_screening_interface
    implicit none (type, external)

    ! Module interface
    private
    public :: set_hydrogenic_screening
contains

    subroutine set_hydrogenic_screening(core_subshell_count)
        ! Module dependencies
        use orbital_csf_basis, only: orbital_count, orbital_two_j
        use hydrogenic_screening, only: orbital_screening_constants
        implicit none (type, external)

        ! Arguments
        integer , intent(in) :: core_subshell_count

        ! Local declarations
        integer :: closed_core_electron_count, orbital_index

        ! Each core subshell is screened by preceding core electrons and half of its own occupancy.
        closed_core_electron_count = 0
        do orbital_index = 1, core_subshell_count
            orbital_screening_constants(orbital_index) = closed_core_electron_count + (orbital_two_j(orbital_index)+1)/2
            closed_core_electron_count = closed_core_electron_count + orbital_two_j(orbital_index) + 1
        end do

        ! The full closed core screens each peel orbital.
        orbital_screening_constants(core_subshell_count+1:orbital_count) = closed_core_electron_count

        return
    end subroutine set_hydrogenic_screening
end module set_hydrogenic_screening_interface
