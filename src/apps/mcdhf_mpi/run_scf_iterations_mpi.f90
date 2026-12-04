! Coordinate the distributed Hamiltonian solve and successive orbital updates.
module run_scf_iterations_mpi_interface
    use input_error_handling, only: flush_answer_prompt, separate_answer
    implicit none (type, external)

    ! Module interface
    private
    public :: run_scf_iterations_mpi
contains

    subroutine run_scf_iterations_mpi(extended_optimal_level, output_wavefunction_path)
        ! Module dependencies
        use mixing_file_format, only: close_mixing_stream
        use mpi_io_errors, only: abort_input_mpi
        use calculation_file_units, only: mixing_output_unit
        use, intrinsic :: iso_fortran_env, only: real64
        use array_memory_management, only: alloc, dalloc
        use transition_block_indices, only: level_block_indices
        use calculation_input_defaults, only: nondefault_options_flag
        use atomic_calculation_state, only: working_tolerance, requested_level_indices, selected_level_count, &
            maximum_scf_iterations, orbital_updates_per_scf_iteration, level_average_weights
        use debug_output_settings, only: rmcdhf_debug_flags
        use eigenstate_expansions, only: shifted_eigenvalues, csf_mixing_coefficients
        use fixed_orbital_flags, only: is_orbital_fixed
        use hamiltonian_symmetry_blocks, only: csf_counts_by_block, eigenvector_counts_by_block, &
            highest_selected_level_by_block, symmetry_block_count
        use standard_io_units, only: stderr_unit, stdin_unit
        use orbital_lagrange_multipliers, only: lagrange_multiplier_values, lagrange_orbital_pair_labels, lagrange_multiplier_count
        use mcp_density_contractions, only: release_contractions, begin_density_epoch
        use rmcdhf_mcp_io, only: mcp_now, profile_stage
        use mpi_state, only: mpi_bcast, mpi_comm_world, mpi_error_code, mpi_logical, mpi_rank
        use symmetry_block_offsets, only: total_csf_count, mixing_coefficient_storage_size, csf_offsets_by_block, &
            eigenvalue_offsets_by_block, mixing_offsets_by_block
        use block_mean_energies, only: mean_energy_by_block
        use orbital_csf_basis, only: csf_count, orbital_count
        use mpi_shared_csf_descriptors, only: release_shared_csf
        use scf_orbital_order, only: orbital_update_order
        use scf_iteration_state, only: orbital_self_consistency_errors, direct_coefficient_capacity, &
            exchange_coefficient_capacity, y_potential_coefficient_capacity, direct_coefficients, exchange_coefficients, &
            y_potential_coefficients, direct_orbital_indices, exchange_coefficient_labels, y_potential_coefficient_labels
        use level_symmetry_metadata, only: level_parity_signs, level_two_j_plus_one
        use scf_orthogonality_control, only: enforce_orbital_orthogonality

        ! Procedure interfaces
        use solve_hamiltonian_blocks_mpi_interface, only: solve_hamiltonian_blocks_mpi
        use update_scf_mixing_mpi_interface, only: update_scf_mixing_mpi
        use calculate_lagrange_multipliers_mpi_interface, only: calculate_lagrange_multipliers_mpi
        use improve_orbital_mpi_interface, only: improve_orbital_mpi
        use find_least_consistent_orbital_interface, only: find_least_consistent_orbital
        use print_radial_wavefunction_interface, only: print_radial_wavefunction

        ! Module dependencies
        use radial_orbital_orthogonalization, only: orthogonalize_radial_orbitals

        ! Procedure interfaces
        use write_scf_radial_wavefunctions_interface, only: write_scf_radial_wavefunctions
        use finish_summary_interface, only: finish_summary
        implicit none (type, external)

        ! Arguments
        logical, intent(in) :: extended_optimal_level
        character  :: output_wavefunction_path*(*)

        ! Local declarations
        integer :: orbital_index, symmetry_block_index, scf_iteration, orbital_update_index, extra_orbital_update, &
            & least_consistent_orbital
        real(real64) :: iteration_started, orbital_started
        real(real64) :: weighted_average_energy, previous_weighted_average_energy, maximum_orbital_damping
        logical :: scf_converged, sort_by_self_consistency, first_davidson_solve
        ! Use a fresh Davidson starting basis for the first solve.
        first_davidson_solve = .true.

        total_csf_count = csf_count

        ! Set the orbital order for Gram-Schmidt orthogonalization.

        if (nondefault_options_flag == 0) then
            sort_by_self_consistency = .false.
        else
            if (mpi_rank == 0) then
                do
                    write (stderr_unit, *) "Orthonomalization order? "
                    write (stderr_unit, *) "     1 -- Update order"
                    write (stderr_unit, *) "     2 -- Self consistency connected"
                    call flush_answer_prompt()
                    read (stdin_unit, *) orbital_index
                    call separate_answer()
                    if (orbital_index == 1) then
                        sort_by_self_consistency = .false.
                    else if (orbital_index == 2) then
                        sort_by_self_consistency = .true.
                    else
                        write (stderr_unit, *) "Input is wrong, redo..."
                        cycle
                    end if
                    exit
                end do
            end if
            call mpi_bcast (sort_by_self_consistency, 1, mpi_logical, 0, mpi_comm_world, mpi_error_code)
        end if

        ! Deallocate storage that will no longer be used

        ! Allocate and fill in auxiliary arrays

        call alloc (csf_offsets_by_block, symmetry_block_count, "csf_offsets_by_block", "run_scf_iterations_mpi")
        call alloc (eigenvalue_offsets_by_block, symmetry_block_count, "eigenvalue_offsets_by_block", "run_scf_iterations_mpi")
        call alloc (mixing_offsets_by_block, symmetry_block_count, "mixing_offsets_by_block", "run_scf_iterations_mpi")
        call alloc (mean_energy_by_block, symmetry_block_count, "mean_energy_by_block", "run_scf_iterations_mpi")

        csf_offsets_by_block(1) = 0
        eigenvalue_offsets_by_block(1) = 0
        mixing_offsets_by_block(1) = 0
        do symmetry_block_index = 2, symmetry_block_count
            csf_offsets_by_block(symmetry_block_index) = csf_offsets_by_block(symmetry_block_index-1) + &
                & csf_counts_by_block(symmetry_block_index - 1)
            eigenvalue_offsets_by_block(symmetry_block_index) = eigenvalue_offsets_by_block(symmetry_block_index-1) + &
                & eigenvector_counts_by_block(symmetry_block_index - 1)
            mixing_offsets_by_block(symmetry_block_index) = mixing_offsets_by_block(symmetry_block_index-1) + &
                & eigenvector_counts_by_block(symmetry_block_index - 1) &
                & *csf_counts_by_block(symmetry_block_index - 1)
        end do

        ! Size of the eigenvector array for all blocks
        mixing_coefficient_storage_size = mixing_offsets_by_block(symmetry_block_count) + &
            & eigenvector_counts_by_block(symmetry_block_count)*csf_counts_by_block(symmetry_block_count)

        if (extended_optimal_level) then
            allocate(shifted_eigenvalues(selected_level_count))
            allocate(csf_mixing_coefficients(mixing_coefficient_storage_size))
            call alloc (level_two_j_plus_one, selected_level_count, "level_two_j_plus_one", "run_scf_iterations_mpi")
            call alloc (level_parity_signs, selected_level_count, "level_parity_signs", "run_scf_iterations_mpi")
        end if

        direct_coefficient_capacity = 64
        exchange_coefficient_capacity = 64
        y_potential_coefficient_capacity = 64
        ! Initialize potential workspaces on every rank.
        call alloc (direct_orbital_indices, direct_coefficient_capacity, "direct_orbital_indices","run_scf_iterations_mpi")
        call alloc (direct_coefficients, direct_coefficient_capacity, "direct_coefficients","run_scf_iterations_mpi")
        call alloc (exchange_coefficient_labels, exchange_coefficient_capacity, "exchange_coefficient_labels", &
            "run_scf_iterations_mpi")
        call alloc (exchange_coefficients, exchange_coefficient_capacity, "exchange_coefficients","run_scf_iterations_mpi")
        call alloc (y_potential_coefficient_labels, y_potential_coefficient_capacity, "y_potential_coefficient_labels", &
            "run_scf_iterations_mpi")
        call alloc (y_potential_coefficients, y_potential_coefficient_capacity, "y_potential_coefficients","run_scf_iterations_mpi")

        ! For (E)OL calculations, determine the level energies and
        ! mixing coefficients

        ! Use a fresh Davidson starting basis for the first solve.
        if (extended_optimal_level) then
            call solve_hamiltonian_blocks_mpi (first_davidson_solve)
            call update_scf_mixing_mpi (weighted_average_energy)
        else
            call begin_density_epoch()
        end if
        previous_weighted_average_energy = 0.0
        first_davidson_solve = .false.
        do scf_iteration = 1, maximum_scf_iterations
            iteration_started = mcp_now()
            if (mpi_rank == 0) write (*, '(/," Iteration number ",1i3,/," --------------------")') scf_iteration

            ! Update the Lagrange multipliers using the current orbital occupations.

            call calculate_lagrange_multipliers_mpi (extended_optimal_level)

            ! Improve all orbitals in turn

            maximum_orbital_damping = 0.0
            if (mpi_rank == 0) write (*, '(41x,"Self-            Damping"/,"Subshell    Energy    Method   P0    ",&
                &"consistency  Norm-1  factor  JP"," MTP INV NNP"/)')
            do orbital_index = 1, orbital_count
                orbital_update_index = orbital_update_order(orbital_index)
                if (is_orbital_fixed(orbital_update_index)) cycle
                orbital_started = mcp_now()
                call improve_orbital_mpi (extended_optimal_level, orbital_update_index, sort_by_self_consistency, &
                    & maximum_orbital_damping)
                call profile_stage("orbital_update",orbital_update_index,0,orbital_started)
            end do
            ! Use extra updates on the least self-consistent varied orbitals.
            do extra_orbital_update = 1, orbital_updates_per_scf_iteration
                call find_least_consistent_orbital (least_consistent_orbital)
                if (least_consistent_orbital == 0) then
                    scf_converged = .true.
                    exit
                else
                    if (orbital_self_consistency_errors(least_consistent_orbital) <= working_tolerance) then
                        scf_converged = .true.
                        exit
                    end if
                end if
                orbital_started = mcp_now()
                call improve_orbital_mpi (extended_optimal_level, least_consistent_orbital, sort_by_self_consistency, &
                    & maximum_orbital_damping)
                call profile_stage("extra_orbital_update",least_consistent_orbital,0,orbital_started)
            end do

            if (extra_orbital_update > orbital_updates_per_scf_iteration) then
                call find_least_consistent_orbital (least_consistent_orbital)

                if (least_consistent_orbital == 0) then
                    scf_converged = .true.
                else
                    if (orbital_self_consistency_errors(least_consistent_orbital) <= working_tolerance) then
                        scf_converged = .true.
                    else
                        scf_converged = .false.
                    end if
                end if

            end if
            if (rmcdhf_debug_flags(24) .and. mpi_rank==0) call print_radial_wavefunction (0)

            ! Orthogonalize after the orbital sweep when per-orbital orthogonality enforcement is disabled.
            if (.not.enforce_orbital_orthogonality) call orthogonalize_radial_orbitals

            ! Write this iteration's radial wavefunctions to the selected output path.

            if (mpi_rank == 0) call write_scf_radial_wavefunctions (output_wavefunction_path)

            if (extended_optimal_level) then
                call release_contractions()
                call solve_hamiltonian_blocks_mpi(first_davidson_solve)
                call update_scf_mixing_mpi (weighted_average_energy)
            end if
            ! Check the relative change in weighted average energy against the SCF tolerance.
            if (abs((weighted_average_energy - previous_weighted_average_energy)/weighted_average_energy) < &
                & 0.001_real64*working_tolerance) scf_converged = .true.
            previous_weighted_average_energy = weighted_average_energy
            call profile_stage("scf_iteration",0,0,iteration_started)
            if (.not.scf_converged) cycle
            if (rmcdhf_debug_flags(25) .and. .not.rmcdhf_debug_flags(24) .and. mpi_rank==0) call print_radial_wavefunction (0)
            exit

        end do

        call release_contractions()
        if (scf_iteration > maximum_scf_iterations) then
            if (mpi_rank==0) write (stderr_unit,*)" Maximum iterations in SCF Exceeded."
        else if (mpi_rank == 0) then
            write (*, "(2x,a,i0,a)") "Status           Converged after ", scf_iteration, " iterations"
        end if

        if (mpi_rank == 0) then
            call close_mixing_stream(mixing_output_unit, abort_input_mpi)
        end if
        if (mpi_rank == 0) call finish_summary
        ! Deallocate storage
        call dalloc (level_average_weights, "level_average_weights", "run_scf_iterations_mpi")

        if (lagrange_multiplier_count > 0) then
            call dalloc (lagrange_orbital_pair_labels, "lagrange_orbital_pair_labels", "run_scf_iterations_mpi")
            call dalloc (lagrange_multiplier_values, "lagrange_multiplier_values", "run_scf_iterations_mpi")
        end if
        call release_shared_csf()

        if (direct_coefficient_capacity > 0) then
            call dalloc (direct_coefficients, "direct_coefficients", "run_scf_iterations_mpi")
            call dalloc (direct_orbital_indices, "direct_orbital_indices", "run_scf_iterations_mpi")
            direct_coefficient_capacity = 0
        end if

        if (exchange_coefficient_capacity > 0) then
            call dalloc (exchange_coefficients, "exchange_coefficients", "run_scf_iterations_mpi")
            call dalloc (exchange_coefficient_labels, "exchange_coefficient_labels", "run_scf_iterations_mpi")
            exchange_coefficient_capacity = 0
        end if

        if (y_potential_coefficient_capacity > 0) then
            call dalloc (y_potential_coefficients, "y_potential_coefficients", "run_scf_iterations_mpi")
            call dalloc (y_potential_coefficient_labels, "y_potential_coefficient_labels", "run_scf_iterations_mpi")
            y_potential_coefficient_capacity = 0
        end if

        if (extended_optimal_level) then
            deallocate(shifted_eigenvalues)
            deallocate(csf_mixing_coefficients)
            call dalloc (level_two_j_plus_one, "level_two_j_plus_one", "run_scf_iterations_mpi")
            call dalloc (level_parity_signs, "level_parity_signs", "run_scf_iterations_mpi")
            call dalloc (highest_selected_level_by_block, "highest_selected_level_by_block", "run_scf_iterations_mpi")
            call dalloc (mean_energy_by_block, "mean_energy_by_block", "run_scf_iterations_mpi")
            call dalloc (level_block_indices, "level_block_indices", "run_scf_iterations_mpi")
            call dalloc (requested_level_indices, "requested_level_indices", "run_scf_iterations_mpi")
        end if
        call dalloc (csf_offsets_by_block, "csf_offsets_by_block", "run_scf_iterations_mpi")
        call dalloc (eigenvalue_offsets_by_block, "eigenvalue_offsets_by_block", "run_scf_iterations_mpi")
        call dalloc (mixing_offsets_by_block, "mixing_offsets_by_block", "run_scf_iterations_mpi")

        return
    end subroutine run_scf_iterations_mpi
end module run_scf_iterations_mpi_interface
