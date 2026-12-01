module transition_level_pairs
    use, intrinsic :: iso_fortran_env, only: real64
    implicit none (type, external)
    private
    public :: process_transition_block, sum_amplitudes

    abstract interface
        subroutine sum_amplitudes(primary, babushkin)
            import real64
            real(real64), intent(inout) :: primary, babushkin
        end subroutine sum_amplitudes
    end interface
contains
    subroutine process_transition_block(operator_parity, unequal_j, same_state, report_here, signed_elements, reduce_amplitudes)
        use angular_momentum_triangle, only: satisfies_angular_triangle
        use atomic_calculation_state, only: speed_of_light_au, hartree_to_wavenumber_cm
        use build_transition_bessel_functions_interface, only: build_transition_bessel_functions
        use eigenstate_expansions, only: final_hamiltonian_energy_shift, initial_hamiltonian_energy_shift, &
            final_shifted_eigenvalues, initial_shifted_eigenvalues
        use level_symmetry_metadata, only: initial_level_two_j_plus_one, final_level_two_j_plus_one, &
            initial_level_parity_signs, final_level_parity_signs
        use selected_level_indices, only: initial_level_count, final_level_count
        use transition_matrix_workspace, only: transition_multipole_rank, transition_multipole_type
        use transition_csf_contraction, only: contract_transition_amplitudes
        use radiative_line_strengths, only: calculate_radiative_line, radiative_line
        use transition_line_report, only: write_transition_line
        integer, intent(in) :: operator_parity
        logical, intent(in) :: unequal_j, same_state, report_here, signed_elements
        procedure(sum_amplitudes), optional :: reduce_amplitudes
        integer :: i, j, rank
        real(real64) :: frequency, gap, primary, babushkin
        type(radiative_line) :: line

        rank = transition_multipole_rank
        if (rank <= 0) return
        transition_multipole_type = merge(0, 1, (-1)**rank == operator_parity)
        do i = 1, initial_level_count
            do j = 1, final_level_count
                if (unequal_j .and. initial_level_two_j_plus_one(i) == final_level_two_j_plus_one(j)) cycle
                if (satisfies_angular_triangle(initial_level_two_j_plus_one(i), final_level_two_j_plus_one(j), 2*rank+1) == 0) cycle
                if (initial_level_parity_signs(i)*final_level_parity_signs(j)*operator_parity < 0) cycle
                gap = final_shifted_eigenvalues(j) + final_hamiltonian_energy_shift - &
                    initial_shifted_eigenvalues(i) - initial_hamiltonian_energy_shift
                if (abs(gap) <= 0.0_real64 .or. (same_state .and. gap < 0.0_real64)) cycle
                frequency = -gap
                call build_transition_bessel_functions(frequency/speed_of_light_au)
                call contract_transition_amplitudes(primary, babushkin, i, j)
                if (present(reduce_amplitudes)) call reduce_amplitudes(primary, babushkin)
                if (.not. report_here) cycle

                line = calculate_radiative_line(i, j, frequency, hartree_to_wavenumber_cm, primary, babushkin)
                call write_transition_line(line, i, j, same_state, signed_elements)
            end do
        end do
    end subroutine process_transition_block
end module transition_level_pairs
