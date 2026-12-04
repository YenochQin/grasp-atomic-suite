module davidson_sparse_initial_estimates
    implicit none (type, external)

    ! Module interface
    private
    public :: estimate_davidson_sparse_eigenpairs
contains
    ! Extract at most the first 1000 basis functions from the requested symmetry block.
    ! Storage is grouped by full-space column, with increasing lower-triangle row indices
    ! from the same block. column_end_offsets(0) is zero and each following entry is inclusive.
    subroutine estimate_davidson_sparse_eigenpairs(full_matrix_order, block_order, initial_vector_count, stored_matrix_values, &
        column_end_offsets, stored_row_indices, initial_estimates, csf_block_indices, target_block)
        ! Module dependencies
        use, intrinsic :: iso_fortran_env, only: output_unit
        use, intrinsic :: iso_fortran_env, only: real64
        use real_vector_initialization, only: initialize_real_vector
        use blas_lapack_interfaces, only: dcopy, dspevx
        implicit none (type, external)

        ! Arguments
        integer, intent(in) :: full_matrix_order
        integer, intent(in) :: block_order
        integer  :: initial_vector_count
        integer, intent(in) :: target_block
        integer, intent(in) :: column_end_offsets(0:*)
        integer, intent(in) :: stored_row_indices(*)
        integer, intent(in) :: csf_block_indices(*)
        real(real64), intent(in) :: stored_matrix_values(*)
        real(real64)  :: initial_estimates(*)

        ! Local declarations
        integer :: estimate_matrix_order, estimate_column_index, full_column_index, sparse_entry_index, row_index_shift, &
            computed_pair_count, lapack_status, allocation_status, estimate_row_index
        integer :: eigensolver_status, estimate_vector_offset, estimate_pair_index

        integer, allocatable :: lapack_integer_work(:), failed_vector_indices(:), block_to_full_index(:)
        real(real64), allocatable :: packed_estimate_matrix(:), initial_eigenvalues(:), &
            initial_block_vectors(:), lapack_real_work(:)

        estimate_matrix_order = min(1000,block_order)
        allocate (packed_estimate_matrix(estimate_matrix_order*(estimate_matrix_order + 1)/2),stat=allocation_status)
        if (allocation_status/=0) call mem_fail(6,estimate_matrix_order*(estimate_matrix_order + 1)/2,"iniest::ap", &
            allocation_status)

        call initialize_real_vector (estimate_matrix_order*(estimate_matrix_order + 1)/2, 0.0_real64, packed_estimate_matrix, 1)

        allocate (initial_eigenvalues(estimate_matrix_order),stat=allocation_status)
        if (allocation_status/=0) call mem_fail(6,estimate_matrix_order,"iniest::eigval",allocation_status)

        allocate (initial_block_vectors(estimate_matrix_order*initial_vector_count),stat=allocation_status)
        if (allocation_status/=0) call mem_fail(6,estimate_matrix_order*initial_vector_count,"iniest::vec",allocation_status)

        allocate (lapack_real_work(8*estimate_matrix_order),stat=allocation_status)
        if (allocation_status/=0) call mem_fail(6,8*estimate_matrix_order,"iniest::work",allocation_status)

        allocate (lapack_integer_work(5*estimate_matrix_order),stat=allocation_status)
        if (allocation_status/=0) call mem_fail(6,5*estimate_matrix_order,"iniest::iwork",allocation_status)

        allocate (failed_vector_indices(estimate_matrix_order),stat=allocation_status)
        if (allocation_status/=0) call mem_fail(6,estimate_matrix_order,"iniest::IFAIL",allocation_status)

        allocate (block_to_full_index(estimate_matrix_order),stat=allocation_status)
        if (allocation_status/=0) call mem_fail(6,estimate_matrix_order,"iniest::jsh",allocation_status)

        ! Convert the sparse columns to LAPACK lower packed storage and save the full-space index map.
        estimate_column_index = 0

        do full_column_index = 1, full_matrix_order
            if (estimate_column_index >= estimate_matrix_order) exit
            if (csf_block_indices(full_column_index) /= target_block) cycle
            estimate_column_index = estimate_column_index + 1
            block_to_full_index(estimate_column_index) = full_column_index
            sparse_entry_index = column_end_offsets(full_column_index-1) + 1
            row_index_shift = full_column_index - estimate_column_index
            do
                packed_estimate_matrix(stored_row_indices(sparse_entry_index)-row_index_shift+(estimate_column_index-1) &
                    *(2*estimate_matrix_order-estimate_column_index)/2) = stored_matrix_values(sparse_entry_index)
                sparse_entry_index = sparse_entry_index + 1
                if (sparse_entry_index > column_end_offsets(full_column_index)) exit
                ! Translate stored row indices by counting indices outside the selected block.
                row_index_shift = row_index_shift + count(csf_block_indices(stored_row_indices(sparse_entry_index &
                    -1):stored_row_indices(sparse_entry_index))/=target_block)
                if (stored_row_indices(sparse_entry_index) - row_index_shift > estimate_matrix_order) exit
            end do
        end do
        ! Request the lowest initial_vector_count roots of the packed estimate matrix.
        call dspevx ("Vectors also", "In a range", "Lower triangular", estimate_matrix_order, &
            packed_estimate_matrix, -1.0_real64, -1.0_real64, 1, initial_vector_count, 0.0_real64, &
            computed_pair_count, initial_eigenvalues, initial_block_vectors, estimate_matrix_order, &
            lapack_real_work, lapack_integer_work, failed_vector_indices, lapack_status)
        eigensolver_status = -abs(lapack_status)
        if (eigensolver_status /= 0) write (output_unit, *) "estimate_davidson_sparse_eigenpairs ierr =", eigensolver_status

        ! Scatter the small eigenvectors into zero-filled full-space columns.
        call initialize_real_vector (full_matrix_order*initial_vector_count, 0.0_real64, initial_estimates, 1)
        estimate_vector_offset = 0
        do estimate_pair_index = 1, initial_vector_count
            do estimate_row_index = 1, estimate_matrix_order
                initial_estimates(estimate_vector_offset+block_to_full_index(estimate_row_index)) &
                    = initial_block_vectors((estimate_pair_index - 1)*estimate_matrix_order + estimate_row_index)
            end do
            estimate_vector_offset = estimate_vector_offset + full_matrix_order
        end do
        ! Append eigenvalues after the stacked full-space eigenvectors.
        call dcopy (initial_vector_count, initial_eigenvalues, 1, &
            initial_estimates(initial_vector_count*full_matrix_order+1), 1)
        deallocate(packed_estimate_matrix)
        deallocate(initial_eigenvalues)
        deallocate(initial_block_vectors)
        deallocate(lapack_real_work)
        deallocate(lapack_integer_work)
        deallocate(failed_vector_indices)
        deallocate(block_to_full_index)

        return
    contains
        subroutine mem_fail(output_unit, element_count, variable_name, allocation_status)
            ! Arguments
            integer, intent(in) :: output_unit, element_count, allocation_status
            character(*), intent(in) :: variable_name
            write(output_unit, "(A,A,A,I0,A,I0)") "Unable to allocate ", variable_name, &
                ": elements=", element_count, ", status=", allocation_status
            error stop "INIEST allocation failed"
        end subroutine mem_fail
    end subroutine estimate_davidson_sparse_eigenpairs
end module davidson_sparse_initial_estimates
