! Contract the multipole operator with the initial and final states and report transition strengths.
module transition_strengths
    implicit none (type, external)

    ! Module interface
    private
    public :: calculate_oscillator_strengths
contains

    ! This routine controls the main sequence of routine calls for the
    ! calculation  of  data for transitions between multiconfiguration
    ! Dirac-Fock energy levels.
    subroutine calculate_oscillator_strengths(name, paths, signed_elements, process_layout, &
        reduce_amplitudes, report_directory)
        ! Module dependencies
        use calculation_state_files, only: state_files
        use mixing_file_format, only: mixing_file
        use transition_basis_blocks, only: transition_csf_basis_ids
        use array_memory_management, only: dalloc
        use transition_basis_blocks, only: initial_transition_block_count, final_transition_block_count
        use atomic_calculation_state, only: electron_count
        use calculation_input_defaults, only: input_mixing_file_kind
        use eigenstate_expansions, only: final_shifted_eigenvalues, initial_shifted_eigenvalues, &
            final_csf_mixing_coefficients, initial_csf_mixing_coefficients
        use transition_matrix_workspace, only: transition_matrix_capacity, hb1, hb2, hc1, hc2, hm1, hm2, jja, jjb, &
            transition_coefficient_capacity, &
            transition_angular_coefficients, &
            transition_bra_csf_indices, transition_ket_csf_indices, transition_integral_coefficient_offsets, &
            packed_transition_integral_labels, requested_multipole_count, requested_multipole_codes
        use selected_level_indices, only: final_level_indices, initial_level_indices
        use level_symmetry_metadata, only: final_level_parity_signs, initial_level_parity_signs, final_level_two_j_plus_one, &
            initial_level_two_j_plus_one
        use transition_off_diagonal_flags, only: different_j_only

        ! Procedure interfaces
        use resize_transition_matrix_arrays_interface, only: resize_transition_matrix_arrays
        use resize_transition_integral_arrays_interface, only: resize_transition_integral_arrays
        use map_merged_orbitals_interface, only: map_merged_orbitals
        use transition_angular_generation, only: prepare_angular_coefficients, read_angular_block
        use read_transition_mixing_coefficients_interface, only: open_transition_mixing_pair, read_transition_mixing_coefficients

        use transition_level_pairs, only: process_transition_block, sum_amplitudes
        use transition_line_report, only: open_transition_csv, close_transition_csv
        implicit none (type, external)

        ! Arguments
        character(*), intent(in) :: name(2)
        integer, intent(in), optional :: process_layout(2)
        procedure(sum_amplitudes), optional :: reduce_amplitudes
        character(*), intent(in), optional :: report_directory

        logical, intent(in) :: signed_elements

        ! Local declarations
        type(mixing_file) :: initial_mixing, final_mixing
        type(state_files), intent(in) :: paths(2)
        integer :: transition_type_index, transition_angular_unit, initial_csf_count, initial_orbital_count, &
            iopar, initial_block_index, final_csf_count, final_orbital_count, final_block_index
        logical :: unequal_j, same_initial_and_final_state, report_here
        same_initial_and_final_state = name(1) == name(2)
        report_here = .true.
        if (present(process_layout)) report_here = process_layout(2) == 0
        if (report_here) call open_transition_csv(name, input_mixing_file_kind == 0, signed_elements, report_directory)
        call resize_transition_matrix_arrays (jja, jjb, hb1, hb2, hc1, hc2, hm1, &
            hm2, packed_transition_integral_labels, transition_integral_coefficient_offsets, transition_matrix_capacity, 1)
        call resize_transition_integral_arrays (transition_bra_csf_indices, transition_ket_csf_indices, &
            transition_angular_coefficients, transition_coefficient_capacity, 1)
        ! Make a connection between the orbitals of the
        ! merged list and the initial and final state lists
        call map_merged_orbitals
        do transition_type_index = 1, requested_multipole_count
            unequal_j = different_j_only(requested_multipole_codes(transition_type_index))
            call open_transition_mixing_pair(initial_mixing, final_mixing, paths, transition_csf_basis_ids, &
                same_initial_and_final_state)
            electron_count = initial_mixing%electron_count
            initial_csf_count = initial_mixing%csf_count
            initial_orbital_count = initial_mixing%orbital_count
            initial_transition_block_count = initial_mixing%block_count
            write (*, *) "   nelec  = ", electron_count
            write (*, *) "   ncftoti = ", initial_csf_count
            write (*, *) "   nwi     = ", initial_orbital_count
            write (*, *) "   nblocki = ", initial_transition_block_count
            write (*, *)

            ! Reuse or generate angular coefficients for all pairs of blocks.
            call prepare_angular_coefficients(iopar, transition_type_index, name, transition_angular_unit, process_layout)
            do initial_block_index = 1, initial_transition_block_count
                call read_transition_mixing_coefficients(initial_mixing, 1)

                ! Scan every final block for each initial block.
                final_mixing%block = 0
                electron_count = final_mixing%electron_count
                final_csf_count = final_mixing%csf_count
                final_orbital_count = final_mixing%orbital_count
                final_transition_block_count = final_mixing%block_count
                write (*, *) "   nelec  = ", electron_count
                write (*, *) "   ncftotf = ", final_csf_count
                write (*, *) "   nwf     = ", final_orbital_count
                write (*, *) "   nblockf = ", final_transition_block_count
                write (*, *)

                do final_block_index = 1, final_transition_block_count
                    call read_transition_mixing_coefficients(final_mixing, 2)
                    call read_angular_block(transition_angular_unit, distributed=present(process_layout))
                    call process_transition_block(iopar, unequal_j, same_initial_and_final_state, report_here, &
                        signed_elements, reduce_amplitudes)
                    ! Deallocate storage; this is allocated in READMIX
                    call dalloc (final_shifted_eigenvalues, "final_shifted_eigenvalues", "calculate_oscillator_strengths")
                    call dalloc (final_csf_mixing_coefficients, "final_csf_mixing_coefficients", "calculate_oscillator_strengths")
                    call dalloc (final_level_indices, "final_level_indices", "calculate_oscillator_strengths")
                    call dalloc (final_level_two_j_plus_one, "final_level_two_j_plus_one", "calculate_oscillator_strengths")
                    call dalloc (final_level_parity_signs, "final_level_parity_signs", "calculate_oscillator_strengths")

                end do
                ! Deallocate storage; this is allocated in READMIX
                call dalloc (initial_shifted_eigenvalues, "initial_shifted_eigenvalues", "calculate_oscillator_strengths")
                call dalloc (initial_csf_mixing_coefficients, "initial_csf_mixing_coefficients", "calculate_oscillator_strengths")
                call dalloc (initial_level_indices, "initial_level_indices", "calculate_oscillator_strengths")
                call dalloc (initial_level_two_j_plus_one, "initial_level_two_j_plus_one", "calculate_oscillator_strengths")
                call dalloc (initial_level_parity_signs, "initial_level_parity_signs", "calculate_oscillator_strengths")

            end do
            if (.not. same_initial_and_final_state) close(final_mixing%unit)
            close(initial_mixing%unit)
            close(transition_angular_unit)
        end do
        call dalloc (requested_multipole_codes, "requested_multipole_codes", "calculate_oscillator_strengths")
        call resize_transition_matrix_arrays (jja, jjb, hb1, hb2, hc1, hc2, hm1, hm2, packed_transition_integral_labels, &
            transition_integral_coefficient_offsets, transition_matrix_capacity, 3)
        call resize_transition_integral_arrays (transition_bra_csf_indices, transition_ket_csf_indices, &
            transition_angular_coefficients, transition_coefficient_capacity, 3)
        if (report_here) call close_transition_csv()
    end subroutine calculate_oscillator_strengths
end module transition_strengths
