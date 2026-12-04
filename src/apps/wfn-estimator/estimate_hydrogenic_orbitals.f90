! Construct initial radial orbitals in a screened hydrogenic potential.
module estimate_hydrogenic_orbitals_interface
    use input_error_handling, only: flush_answer_prompt, separate_answer
    implicit none (type, external)

    ! Module interface
    private
    public :: estimate_hydrogenic_orbitals
contains

    subroutine estimate_hydrogenic_orbitals(matched_orbital_indices, matched_subshell_count, &
        revise_screening_constants, estimation_method)
        ! Module dependencies
        use, intrinsic :: iso_fortran_env, only: input_unit
        use, intrinsic :: iso_fortran_env, only: real64
        use atomic_calculation_state, only: nuclear_charge
        use initial_orbital_selection, only: max_orbitals, orbital_initialized
        use orbital_csf_basis, only: orbital_energy_parameters, orbital_principal_n, orbital_kappa, orbital_symmetry_labels
        use radial_wavefunctions, only: radial_large_components, radial_small_components, orbital_origin_parameters, &
            orbital_last_grid_index
        use initial_orbital_source, only: orbital_source_description
        use hydrogenic_screening, only: orbital_screening_constants
        use standard_io_units, only: stderr_unit
        use dirac_coulomb_radial_orbital, only: evaluate_dirac_coulomb_orbital
        implicit none (type, external)

        ! Arguments and local declarations
        integer , intent(in) :: matched_subshell_count
        logical , intent(in) :: revise_screening_constants
        integer , intent(in) :: matched_orbital_indices(max_orbitals)
        integer :: matched_subshell_index, orbital_index
        integer, intent(in) :: estimation_method
        real(real64) :: effective_nuclear_charge, effective_nuclear_charge_shift
        character(len=48) :: custom_shift_description

        ! The same additive shift applies to every selected orbital in method 4.
        effective_nuclear_charge_shift = 0.0_real64
        custom_shift_description = ""
        if (estimation_method == 4)  then
            write (stderr_unit, "(A)") "Enter the shift to the screened nuclear charge:"
            call flush_answer_prompt()
            read  (input_unit, *) effective_nuclear_charge_shift
            call separate_answer()
            write (custom_shift_description, "(A,G0.8)") ", custom Z shift = ", effective_nuclear_charge_shift
        end if
        write (stderr_unit, "(A)") "Screened hydrogenic estimates (effective nuclear charge)"
        do matched_subshell_index = 1, matched_subshell_count
            orbital_index = matched_orbital_indices(matched_subshell_index)
            if (orbital_initialized(orbital_index)) cycle
            if (revise_screening_constants) then
                write (stderr_unit, "(A,I0,A,A)") "Enter the screening constant for ", &
                    orbital_principal_n(orbital_index), trim(orbital_symmetry_labels(orbital_index)), ":"
                call flush_answer_prompt()
                read (input_unit, *) orbital_screening_constants(orbital_index)
                call separate_answer()
            end if
            effective_nuclear_charge = nuclear_charge - orbital_screening_constants(orbital_index) + effective_nuclear_charge_shift
            write (stderr_unit, "(2X,I0,A,A,F0.6)") orbital_principal_n(orbital_index), &
                trim(orbital_symmetry_labels(orbital_index)), "  Z_eff = ", effective_nuclear_charge
            call evaluate_dirac_coulomb_orbital (orbital_principal_n(orbital_index), orbital_kappa(orbital_index), &
                & effective_nuclear_charge, &
                & orbital_energy_parameters(orbital_index), &
                & orbital_origin_parameters(orbital_index), radial_large_components(:,orbital_index), &
                radial_small_components(:,orbital_index), orbital_last_grid_index(orbital_index))
            orbital_initialized(orbital_index) = .true.
            write (orbital_source_description(orbital_index), "(A,G0.8,2A)") &
                "Screened hydrogenic (Z_eff = ", effective_nuclear_charge, trim(custom_shift_description), ")"
        end do
        write (stderr_unit, *)
        return
    end subroutine estimate_hydrogenic_orbitals
end module estimate_hydrogenic_orbitals_interface
