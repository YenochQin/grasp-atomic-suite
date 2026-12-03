module read_biorthogonal_mcp_interface
    implicit none (type, external)

    ! Module interface
    private
    public :: read_biorthogonal_mcp
contains

    ! Read the sorted angular coefficients and apply the CI counter-transformation.
    subroutine read_biorthogonal_mcp (state_name,startup_directory,state_side,global_trace_level,mixing_file_kind,output_path)
        ! Module dependencies
        use biorthogonal_subshell_layout, only: biorthogonal_angular_unit
        use mixing_file_format, only: mixing_file, open_transformed_mixing_stream, write_mixing_block, close_mixing_stream
        use mpi_io_errors, only: abort_input_mpi
        use input_error_handling, only: fail_input_io
        use, intrinsic :: iso_fortran_env, only: real64
        use grasp_parameters,   only: orbital_index_radix, max_orbitals
        use array_memory_management, only: alloc, dalloc
        use eigenstate_expansions, only: hamiltonian_energy_shift, shifted_eigenvalues, csf_mixing_coefficients
        use orbital_csf_basis,           only: csf_count
        use selected_level_indices, only: active_level_indices, active_level_count
        use level_symmetry_metadata, only: level_parity_signs, level_two_j_plus_one
        use mcp_coefficient_storage, only: mcp_coefficient_values, mcp_packed_orbital_pairs, mcp_coefficient_end_offsets, &
            mcp_bra_csf_indices, mcp_ket_csf_indices, mcp_coefficient_count, mcp_integral_count
        use biorthogonal_subshell_layout,         only: kappa_group_count, initial_orbital_counts_by_group, &
            final_orbital_counts_by_group, initial_orbital_positions_by_group, final_orbital_positions_by_group, &
            initial_core_counts_by_group, final_core_counts_by_group, initial_orbitals_by_group, final_orbitals_by_group, &
            initial_kappa_group_by_orbital, final_kappa_group_by_orbital, max_biorthogonal_kappa_groups
        use biorthogonal_subshell_mapping,        only: active_orbitals_by_group, active_orbital_positions_by_group
        use biorthogonal_orbital_rotations,         only: initial_orbital_rotation_values, final_orbital_rotation_values
        use transition_basis_blocks, only: transition_block_count
        use mpi_state, only: mpi_rank

        ! Procedure interfaces
        use transform_ci_coefficients_interface, only: transform_ci_coefficients
        use read_state_mixing_coefficients_interface, only: read_state_mixing_coefficients
        implicit none (type, external)

        ! Local declarations
        type(mixing_file) :: input_file
        integer :: biorthogonal_mixing_output_unit, io_status

        ! Arguments
        character(*), intent(in) :: state_name
        character(len=128), intent(in) :: startup_directory
        character(*), intent(in) :: output_path
        integer, intent(in) :: state_side, global_trace_level, mixing_file_kind

        ! Local constants
        !   Set the encoding key and its square
        integer, parameter :: orbital_label_radix_squared = orbital_index_radix*orbital_index_radix, nvmax=100
        real(real64), parameter :: cutoff = 1.0e-10_real64

        ! Local declarations
        integer :: kappa_group_by_orbital(max_orbitals)
        integer :: orbital_counts_by_group(max_biorthogonal_kappa_groups), inactive_counts_by_group(max_biorthogonal_kappa_groups)
        real(real64) :: ci_rotation_matrices(20*max_biorthogonal_kappa_groups*max_biorthogonal_kappa_groups)
        real(real64), pointer :: transfer_power_workspace(:), transformed_ci_workspace(:)
        integer :: trace_level, local_trace_level, kappa_group_index, orbital_position_in_group, symmetry_block_index, &
            & cached_csf_count, cached_orbital_count, &
                & cached_kappa_group_count, &
            rotation_group_index, ci_rotation_offset
        integer :: copied_orbital_index
        integer :: mapped_orbital_index
        integer :: rotation_element_index
        integer :: integral_record_index
        integer :: coefficient_record_index
        local_trace_level = 00
        trace_level = max(global_trace_level,local_trace_level)
        trace_level = 00

        ! Set up data for the initial and final state case respectively
        if (state_side==1) then
            do kappa_group_index = 1,max_biorthogonal_kappa_groups
                orbital_counts_by_group(kappa_group_index) = initial_orbital_counts_by_group(kappa_group_index)
                inactive_counts_by_group(kappa_group_index) = initial_core_counts_by_group(kappa_group_index)
            end do

            do copied_orbital_index = 1,max_orbitals
                kappa_group_by_orbital(copied_orbital_index) = initial_kappa_group_by_orbital(copied_orbital_index)
            end do

            do orbital_position_in_group = 1,max_biorthogonal_kappa_groups
                do kappa_group_index = 1,max_biorthogonal_kappa_groups
                    active_orbitals_by_group(kappa_group_index,orbital_position_in_group) = &
                        & initial_orbitals_by_group(kappa_group_index,orbital_position_in_group)
                end do
            end do

            do mapped_orbital_index = 1,max_orbitals
                do kappa_group_index = 1,max_biorthogonal_kappa_groups
                    active_orbital_positions_by_group(kappa_group_index,mapped_orbital_index) = &
                        & initial_orbital_positions_by_group(kappa_group_index,mapped_orbital_index)
                end do
            end do

            do rotation_element_index = 1,20*max_biorthogonal_kappa_groups*max_biorthogonal_kappa_groups
                ci_rotation_matrices(rotation_element_index) = initial_orbital_rotation_values(rotation_element_index)
            end do

        else if (state_side==2) then

            do kappa_group_index = 1,max_biorthogonal_kappa_groups
                orbital_counts_by_group(kappa_group_index) = final_orbital_counts_by_group(kappa_group_index)
                inactive_counts_by_group(kappa_group_index) = final_core_counts_by_group(kappa_group_index)
            end do

            do copied_orbital_index = 1,max_orbitals
                kappa_group_by_orbital(copied_orbital_index) = final_kappa_group_by_orbital(copied_orbital_index)
            end do

            do orbital_position_in_group = 1,max_biorthogonal_kappa_groups
                do kappa_group_index = 1,max_biorthogonal_kappa_groups
                    active_orbitals_by_group(kappa_group_index,orbital_position_in_group) = &
                        & final_orbitals_by_group(kappa_group_index,orbital_position_in_group)
                end do
            end do

            do mapped_orbital_index = 1,max_orbitals
                do kappa_group_index = 1,max_biorthogonal_kappa_groups
                    active_orbital_positions_by_group(kappa_group_index,mapped_orbital_index) = &
                        & final_orbital_positions_by_group(kappa_group_index,mapped_orbital_index)
                end do
            end do

            do rotation_element_index = 1,20*max_biorthogonal_kappa_groups*max_biorthogonal_kappa_groups
                ci_rotation_matrices(rotation_element_index) = final_orbital_rotation_values(rotation_element_index)
            end do
        end if

        rewind (biorthogonal_angular_unit)
        do symmetry_block_index = 1, transition_block_count
            ! Read the CI vectors
            call read_state_mixing_coefficients(trim(startup_directory)//"/"//state_name, mixing_file_kind, &
                symmetry_block_index, input_file)
            call alloc (transfer_power_workspace, csf_count*active_level_count, "transfer_power_workspace", "read_biorthogonal_mcp")
            call alloc (transformed_ci_workspace, csf_count*active_level_count, "transformed_ci_workspace", "read_biorthogonal_mcp")
            ! Read the angular record for this symmetry block.
            read(biorthogonal_angular_unit) cached_csf_count,cached_orbital_count,cached_kappa_group_count
            do rotation_group_index = 1,kappa_group_count

                ! Advance the rotation offset even when this kappa has no orbitals for the current state.
                if (rotation_group_index==1) then
                    ci_rotation_offset = 1
                else
                    ci_rotation_offset = ci_rotation_offset + orbital_counts_by_group(rotation_group_index-1)** 2
                end if
                read(biorthogonal_angular_unit) mcp_integral_count,mcp_coefficient_count
                ! Ranks with zero angular coefficients still participate in collective operations.
                call alloc (mcp_bra_csf_indices,mcp_coefficient_count, "mcp_bra_csf_indices", "read_biorthogonal_mcp")
                call alloc (mcp_ket_csf_indices,mcp_coefficient_count, "mcp_ket_csf_indices", "read_biorthogonal_mcp")
                call alloc (mcp_packed_orbital_pairs,mcp_integral_count, "mcp_packed_orbital_pairs", "read_biorthogonal_mcp")
                call alloc (mcp_coefficient_values,mcp_coefficient_count, "mcp_coefficient_values", "read_biorthogonal_mcp")
                call alloc (mcp_coefficient_end_offsets,mcp_integral_count, "mcp_coefficient_end_offsets", "read_biorthogonal_mcp")

                do integral_record_index = 1,mcp_integral_count
                    read(biorthogonal_angular_unit) mcp_packed_orbital_pairs(integral_record_index), &
                        & mcp_coefficient_end_offsets(integral_record_index)
                end do
                do coefficient_record_index = 1,mcp_coefficient_count
                    read(biorthogonal_angular_unit) mcp_coefficient_values(coefficient_record_index), &
                        & mcp_bra_csf_indices(coefficient_record_index),mcp_ket_csf_indices(coefficient_record_index)
                end do
                ! Counter-transform the CI vectors for this kappa.
                if (orbital_counts_by_group(rotation_group_index) > 0) &
                    call transform_ci_coefficients(csf_mixing_coefficients(:), csf_count, active_level_count, &
                        & rotation_group_index, &
                        orbital_counts_by_group(rotation_group_index), ci_rotation_matrices(ci_rotation_offset), &
                & inactive_counts_by_group(rotation_group_index), local_trace_level, transformed_ci_workspace, &
                    & transfer_power_workspace)
                ! Deallocate storage for this kappa.
                call dalloc (mcp_bra_csf_indices, "mcp_bra_csf_indices", "read_biorthogonal_mcp")
                call dalloc (mcp_ket_csf_indices, "mcp_ket_csf_indices", "read_biorthogonal_mcp")
                call dalloc (mcp_packed_orbital_pairs, "mcp_packed_orbital_pairs", "read_biorthogonal_mcp")
                call dalloc (mcp_coefficient_values, "mcp_coefficient_values", "read_biorthogonal_mcp")
                call dalloc (mcp_coefficient_end_offsets, "mcp_coefficient_end_offsets", "read_biorthogonal_mcp")

            end do

            call dalloc (transfer_power_workspace, "transfer_power_workspace", "read_biorthogonal_mcp")
            call dalloc (transformed_ci_workspace, "transformed_ci_workspace", "read_biorthogonal_mcp")
            ! Write the rotated CI vectors using the source symmetry directory and basis digest.
            if (mpi_rank == 0) then
                if (symmetry_block_index == 1) then
                    call open_transformed_mixing_stream(input_file, trim(output_path), &
                        biorthogonal_mixing_output_unit, io_status)
                    if (io_status /= 0) call fail_input_io(io_status, -1, &
                        "Cannot create "//trim(output_path), abort_input_mpi)
                end if
                call write_mixing_block(biorthogonal_mixing_output_unit, symmetry_block_index, active_level_indices, &
                    hamiltonian_energy_shift + shifted_eigenvalues, csf_mixing_coefficients, abort_input_mpi)
            end if

            deallocate(shifted_eigenvalues)
            deallocate(csf_mixing_coefficients)
            call dalloc (active_level_indices, "active_level_indices", "read_biorthogonal_mcp")
            call dalloc (level_two_j_plus_one, "level_two_j_plus_one", "read_biorthogonal_mcp")
            call dalloc (level_parity_signs, "level_parity_signs", "read_biorthogonal_mcp")
        end do
        close (biorthogonal_angular_unit)
        close (input_file%unit)
        if (mpi_rank == 0) call close_mixing_stream(biorthogonal_mixing_output_unit, abort_input_mpi)
        return
    end subroutine read_biorthogonal_mcp
end module read_biorthogonal_mcp_interface
