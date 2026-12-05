! Report the inputs used to construct the initial orbitals.
module write_input_summary_interface
    implicit none (type, external)

    private
    public :: write_input_summary
contains
    subroutine write_input_summary(report_unit, state_name, header_path, core_subshell_count)
        ! Module dependencies
        use atomic_calculation_state, only: electron_count, nuclear_charge, speed_of_light_au
        use nuclear_model_parameters_state, only: nuclear_model_parameter_count, nuclear_model_parameters
        use orbital_csf_basis, only: orbital_count
        use radial_grid_state, only: radial_point_count, radial_grid
        use radial_grid_setup, only: write_radial_grid_parameters
        implicit none (type, external)

        ! Arguments
        integer, intent(in) :: report_unit, core_subshell_count
        character(len=*), intent(in) :: state_name, header_path

        write (report_unit, "(/,2A)") "State: ", trim(state_name)
        write (report_unit, "(2A)") "TOML header: ", header_path
        write (report_unit, "(A,I0,A,I0,A,I0)") "Electrons: ", electron_count, &
            " | Orbitals: ", orbital_count, " | Closed-core subshells: ", core_subshell_count
        if (nuclear_model_parameter_count == 2) then
            write (report_unit, "(A,F0.6,A)") "Nuclear charge (nuclear_charge) = ", nuclear_charge, " | Fermi"
            write (report_unit, "(A,ES20.12E3,A,ES20.12E3)") "  Half-density radius (Bohr radii) = ", nuclear_model_parameters(1), &
                "  Diffuseness (Bohr radii) = ", nuclear_model_parameters(2)
        else
            write (report_unit, "(A,F0.6,A)") "Nuclear charge (nuclear_charge) = ", nuclear_charge, " | Point"
        end if
        write (report_unit, "(A,F16.10)") "Speed of light (atomic units): ", speed_of_light_au
        write (report_unit, "(A,I0,A,ES20.12E3)") "Radial grid: ", radial_point_count, &
            " points | Outer radius (Bohr radii) = ", radial_grid(radial_point_count)
        call write_radial_grid_parameters(report_unit)
    end subroutine write_input_summary
end module write_input_summary_interface
