! Read the nuclear, radial-grid, and level-selection settings for a hyperfine calculation.
module read_hyperfine_options_interface
    implicit none (type, external)

    ! Module interface
    private
    public :: read_hyperfine_options
contains

    ! Interactively determines the data governing the HFS problem.
    !
    ! Written by Farid A. Parpia. Last revision: 15 Dec 1992
    subroutine read_hyperfine_options(state_name)
        use calculation_state_files, only: orbital_input_path
        use isotope_data_input, only: read_isotope_data
        use property_radial_grid, only: initialize_property_radial_grid
        use nuclear_coulomb_potential, only: calculate_nuclear_coulomb_potential
        use radial_wavefunction_input, only: read_radial_wavefunction_file
        implicit none (type, external)

        ! Arguments
        character(len=24), intent(in) :: state_name

        ! Local declarations
        character(len=128) :: isotope_file_path
        ! Read the nuclear parameters from isodata.
        isotope_file_path = "isodata"
        call read_isotope_data (isotope_file_path)
        call initialize_property_radial_grid
        ! Generate $- r \times V_nuc (r)$
        call calculate_nuclear_coulomb_potential
        ! Load the radial wavefunctions

        call read_radial_wavefunction_file (orbital_input_path(state_name))

        return
    end subroutine read_hyperfine_options
end module read_hyperfine_options_interface
