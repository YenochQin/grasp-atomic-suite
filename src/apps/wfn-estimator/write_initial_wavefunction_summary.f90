! Report the current radial estimates and the method used to initialize each orbital.
module write_initial_wavefunction_summary_interface
    implicit none (type, external)

    private
    public :: write_initial_wavefunction_summary
contains
    subroutine write_initial_wavefunction_summary(report_unit)
        ! Module dependencies
        use orbital_csf_basis, only: orbital_count, orbital_energy_parameters, orbital_origin_exponents, orbital_principal_n, &
            orbital_symmetry_labels
        use radial_wavefunctions, only: current_radial_orbitals
        use initial_orbital_source, only: orbital_source_description
        use weighted_radial_overlap, only: integrate_weighted_radial_overlap
        implicit none (type, external)

        ! Arguments
        integer, intent(in) :: report_unit

        ! Use the same right edges for the numeric column headings and values.
        character(len=12), parameter :: subshell_heading = "Subshell"
        character(*), parameter :: heading_format = "(A,1X,A24,1X,A16,1X,A16,1X,A24,1X,A15,2X,A)"
        character(*), parameter :: row_format = "(A,1X,ES24.8E3,1X,ES16.8E3,1X,ES16.8E3,1X,ES24.8E3,1X,I15,2X,A)"
        character(*), parameter :: real_separator = repeat("-", 16)

        ! Local declarations
        integer :: orbital_index
        character(len=len(subshell_heading)) :: orbital_label

        write (report_unit, heading_format) subshell_heading, "Binding energy (hartree)", "Origin parameter", &
            "Origin exponent", "Mean radius (Bohr radii)", "Last grid index", "Initial source"
        write (report_unit, heading_format) repeat("-", len(subshell_heading)), repeat("-", 24), real_separator, &
            real_separator, repeat("-", 24), repeat("-", 15), repeat("-", len("Initial source"))
        do orbital_index = 1, orbital_count
            write (orbital_label, "(I0,A)") orbital_principal_n(orbital_index), &
                trim(orbital_symmetry_labels(orbital_index))
            write (report_unit, row_format) orbital_label, &
                orbital_energy_parameters(orbital_index), current_radial_orbitals%origin_parameters(orbital_index), &
                orbital_origin_exponents(orbital_index), integrate_weighted_radial_overlap(orbital_index, orbital_index, 1), &
                current_radial_orbitals%last_grid_index(orbital_index), trim(orbital_source_description(orbital_index))
        end do
    end subroutine write_initial_wavefunction_summary
end module write_initial_wavefunction_summary_interface
