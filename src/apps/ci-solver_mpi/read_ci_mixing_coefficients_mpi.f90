module read_ci_mixing_coefficients_mpi_interface
    implicit none (type, external)

    ! Module interface
    private
    public :: read_ci_mixing_coefficients_mpi
contains

    ! Read the requested eigenpairs for each symmetry block.
    subroutine read_ci_mixing_coefficients_mpi (block_labels)
        ! Module dependencies
        use array_memory_management, only: alloc
        use atomic_calculation_state, only: requested_level_indices, selected_level_count
        use hamiltonian_symmetry_blocks, only: eigenvector_counts_by_block, &
            highest_selected_level_by_block, symmetry_block_count
        use transition_basis_blocks,           only: level_block_indices
        use mpi_state, only: mpi_bcast, mpi_comm_world, mpi_error_code, mpi_integer, mpi_integer4, mpi_rank
        use block_level_selection, only: read_block_level_selection
        use mpi_io_errors, only: abort_input_mpi
        implicit none (type, external)

        ! Arguments
        character(len=8), intent(in) :: block_labels(*)

        ! Local declarations
        integer :: completed_level_count, symmetry_block_index, level_index

        ! Read the selection on rank 0 and broadcast it.

        call alloc (highest_selected_level_by_block, symmetry_block_count, "highest_selected_level_by_block", &
            "read_ci_mixing_coefficients_mpi")
        call alloc (eigenvector_counts_by_block, symmetry_block_count, "eigenvector_counts_by_block", &
            "read_ci_mixing_coefficients_mpi")

        if (mpi_rank == 0) then
            call read_block_level_selection (block_labels, abort_input_mpi)
        end if

        call mpi_bcast (eigenvector_counts_by_block, symmetry_block_count, mpi_integer, 0,               &
            mpi_comm_world, mpi_error_code)
        call mpi_bcast (highest_selected_level_by_block, symmetry_block_count, mpi_integer, 0,             &
            mpi_comm_world, mpi_error_code)
        call mpi_bcast (selected_level_count, 1, mpi_integer, 0, mpi_comm_world, mpi_error_code)

        if (selected_level_count /= 0) then
            if (mpi_rank /= 0) then
                call alloc (requested_level_indices, selected_level_count, "requested_level_indices", &
                    "read_ci_mixing_coefficients_mpi")
            end if

            call mpi_bcast (requested_level_indices, selected_level_count, mpi_integer4, 0,            &
                mpi_comm_world, mpi_error_code)
        end if

        ! Map each selected level to its symmetry block.
        call alloc (level_block_indices, selected_level_count, "level_block_indices", "read_ci_mixing_coefficients_mpi")
        completed_level_count = 0
        do symmetry_block_index = 1, symmetry_block_count
            do level_index = 1, eigenvector_counts_by_block(symmetry_block_index)
                level_block_indices(level_index + completed_level_count) = symmetry_block_index
            end do
            completed_level_count = completed_level_count + eigenvector_counts_by_block(symmetry_block_index)
        end do
        if (completed_level_count /= selected_level_count) stop "read_ci_mixing_coefficients_mpi: selected level count mismatch"
        return
    end subroutine read_ci_mixing_coefficients_mpi
end module read_ci_mixing_coefficients_mpi_interface
