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
        use radial_wavefunctions, only: orbital_last_grid_index, orbital_origin_parameters
        use initial_orbital_source, only: orbital_source_description
        use weighted_radial_overlap, only: integrate_weighted_radial_overlap
        implicit none (type, external)

        ! Arguments
        integer, intent(in) :: report_unit

        ! Local declarations
        integer :: orbital_index
        character(len=12) :: orbital_label

        if (any(orbital_source_description(:orbital_count) == "Hyd")) then
            write (report_unit, "(A)") "Hyd = screened hydrogenic"
        end if
        write (report_unit, "(A12,4(1X,A16),1X,A15,2X,A)") &
            "Orbital", "E parameter (Eh)", "P0", "Gamma", "<r> (a0)", "Last grid point", "Source"
        do orbital_index = 1, orbital_count
            write (orbital_label, "(I0,A)") orbital_principal_n(orbital_index), &
                trim(orbital_symmetry_labels(orbital_index))
            write (report_unit, "(A12,4(1X,ES16.8E3),1X,I15,2X,A)") trim(orbital_label), &
                orbital_energy_parameters(orbital_index), orbital_origin_parameters(orbital_index), &
                orbital_origin_exponents(orbital_index), integrate_weighted_radial_overlap(orbital_index, orbital_index, 1), &
                orbital_last_grid_index(orbital_index), trim(orbital_source_description(orbital_index))
        end do
    end subroutine write_initial_wavefunction_summary
end module write_initial_wavefunction_summary_interface
