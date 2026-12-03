! Form starting eigenvector estimates from the stored sparse Hamiltonian.
module initialize_sparse_eigenvectors_interface
    implicit none (type, external)

    ! Module interface
    private
    public :: initialize_sparse_eigenvectors
contains

    subroutine initialize_sparse_eigenvectors (initial_submatrix_limit, csf_count, mpi_rank, mpi_process_count, &
        initial_vector_count, trial_basis, restart_matrix_unit, hamiltonian_energy_shift)
        ! Module dependencies
        use, intrinsic :: iso_fortran_env, only: real64
        use array_memory_management, only: alloc, dalloc

        ! Procedure interfaces
        use blas_lapack_interfaces, only: dcopy, dspevx

        ! Module dependencies
        use real_vector_initialization, only: initialize_real_vector
        use mpi_utilities, only: allreduce_mpi_real_sum

        ! Procedure interfaces
        use blas_lapack_interfaces, only: slamch
        implicit none (type, external)

        ! Arguments
        integer, intent(in) :: initial_submatrix_limit, csf_count, mpi_rank, mpi_process_count, initial_vector_count, &
            & restart_matrix_unit
        real(real64), intent(in) :: hamiltonian_energy_shift
        real(real64), intent(inout):: trial_basis(*)

        ! Local declarations
        real(real64), pointer :: packed_submatrix(:), trial_eigenvalues(:), submatrix_eigenvectors(:), real_workspace(:), &
            & stored_row_values(:)
        integer, pointer :: integer_workspace(:), failed_eigenvector_indices(:), stored_partner_indices(:)
        integer :: in, initial_submatrix_order, file_csf_count, file_first_order_cutoff, file_mpi_rank, &
            & file_mpi_process_count, lapack_status, &
            initialization_status, matrix_row_index, packed_row_offset, stored_entry_count, stored_entry_index, &
                & computed_eigenvector_count
        integer :: trial_vector_index
        real(real64) :: stored_closed_shell_breit_shift, absolute_eigenvalue_tolerance
        ! Limit the leading submatrix used to initialize the trial vectors.
        initial_submatrix_order = min (initial_submatrix_limit, csf_count)

        call alloc (packed_submatrix, (initial_submatrix_order*(initial_submatrix_order+1))/2, "AP", &
            & "initialize_sparse_eigenvectors")
        call initialize_real_vector ((initial_submatrix_order*(initial_submatrix_order+1))/2, 0.0_real64, packed_submatrix, 1)

        call alloc (stored_row_values, csf_count, "HMX", "initialize_sparse_eigenvectors")
        call alloc (stored_partner_indices, csf_count, "IROW", "initialize_sparse_eigenvectors")
        read (restart_matrix_unit) file_csf_count, file_first_order_cutoff, file_mpi_rank, file_mpi_process_count
        if (csf_count /= file_csf_count .or.  mpi_rank /= file_mpi_rank                      &
            .or. file_mpi_process_count /= mpi_process_count)                        &
            stop "initialize_sparse_eigenvectors: restart file CSF count mismatch"

        ! Store the lower-triangular rows as upper-triangular columns for LAPACK.

        do matrix_row_index = mpi_rank + 1, initial_submatrix_order, mpi_process_count
            packed_row_offset = (matrix_row_index*(matrix_row_index-1))/2
            read (restart_matrix_unit) stored_entry_count,stored_closed_shell_breit_shift, &
                & (stored_row_values(stored_entry_index),stored_entry_index=1,stored_entry_count), &
                (stored_partner_indices(stored_entry_index),stored_entry_index=1,stored_entry_count)
            stored_row_values(stored_entry_count) = stored_row_values(stored_entry_count) - hamiltonian_energy_shift
            ! Shift the diagonal
            do stored_entry_index = 1, stored_entry_count
                packed_submatrix(stored_partner_indices(stored_entry_index) + packed_row_offset) = &
                    & stored_row_values(stored_entry_index)
            end do
        end do

        ! Combine the leading submatrix across ranks.

        call allreduce_mpi_real_sum (packed_submatrix, (initial_submatrix_order*(initial_submatrix_order+1))/2)

        call dalloc (stored_row_values,"HMX", "initialize_sparse_eigenvectors")
        call dalloc (stored_partner_indices, "irow", "initialize_sparse_eigenvectors")

        call alloc (trial_eigenvalues,initial_submatrix_order,"EIGVAL","initialize_sparse_eigenvectors")
        call alloc (submatrix_eigenvectors,initial_submatrix_order*initial_vector_count,"VEC","initialize_sparse_eigenvectors")
        call alloc (real_workspace,8*initial_submatrix_order,"real_workspace","initialize_sparse_eigenvectors")
        call alloc (integer_workspace,5*initial_submatrix_order,"integer_workspace","initialize_sparse_eigenvectors" )
        call alloc (failed_eigenvector_indices,initial_submatrix_order, "IFAIL","initialize_sparse_eigenvectors" )

        absolute_eigenvalue_tolerance = 2*slamch("S")
        ! Diagonalize the leading submatrix for the initial trial vectors.
        call dspevx ("V","I","U",                                     &
            initial_submatrix_order,packed_submatrix,-1.0_real64,-1.0_real64,1,initial_vector_count,absolute_eigenvalue_tolerance, &
            computed_eigenvector_count,trial_eigenvalues,submatrix_eigenvectors,initial_submatrix_order,real_workspace, &
                & integer_workspace,failed_eigenvector_indices,lapack_status)
        initialization_status = -abs (lapack_status)

        call initialize_real_vector (csf_count*initial_vector_count, 0.0_real64, trial_basis, 1)
        ! Embed the trial vectors in the full CSF basis.
        do trial_vector_index = 1, initial_vector_count
            call dcopy (initial_submatrix_order, &
                & submatrix_eigenvectors(initial_submatrix_order*(trial_vector_index-1)+1:initial_submatrix_order*( &
                & trial_vector_index-1)+(initial_submatrix_order)),1, trial_basis(csf_count*(trial_vector_index-1)+1), 1)
        end do
        call dcopy (initial_vector_count, trial_eigenvalues,1,trial_basis(initial_vector_count*csf_count+1),1)

        call dalloc (packed_submatrix, "AP", "initialize_sparse_eigenvectors")
        call dalloc (trial_eigenvalues,"EIGVAL", "initialize_sparse_eigenvectors")
        call dalloc (submatrix_eigenvectors, "VEC", "initialize_sparse_eigenvectors")
        call dalloc (real_workspace, "real_workspace", "initialize_sparse_eigenvectors")
        call dalloc (integer_workspace, "integer_workspace", "initialize_sparse_eigenvectors")
        call dalloc (failed_eigenvector_indices, "IFAIL", "initialize_sparse_eigenvectors")

        return
    end subroutine initialize_sparse_eigenvectors
end module initialize_sparse_eigenvectors_interface
