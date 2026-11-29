! Prepare the nuclear and orbital data needed by the isotope-shift operators.
module prepare_isotope_calculation_interface
    implicit none (type, external)

    ! Module interface
    private
    public :: prepare_isotope_calculation
contains

    ! Interactively determines the data governing the SMS problem.
    !
    ! Written by Farid A. Parpia. Last revision: 15 Dec 1992
    subroutine prepare_isotope_calculation(name)
        use calculation_state_files, only: orbital_input_path
        use isotope_data_input, only: read_isotope_data
        use property_radial_grid, only: initialize_property_radial_grid
        use nuclear_coulomb_potential, only: calculate_nuclear_coulomb_potential
        use radial_wavefunction_input, only: read_radial_wavefunction_file
        implicit none (type, external)

        ! Arguments
        character, intent(in) :: name*24

        ! Read the nuclear parameters from isodata.
        call read_isotope_data ("isodata")
        call initialize_property_radial_grid
        ! Generate $- r \times V_nuc (r)$
        call calculate_nuclear_coulomb_potential
        ! Load the radial wavefunctions
        call read_radial_wavefunction_file (orbital_input_path(name))
        return
    end subroutine prepare_isotope_calculation
end module prepare_isotope_calculation_interface
