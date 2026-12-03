! Form starting eigenvector estimates using a dense Hamiltonian submatrix.
module initialize_dense_eigenvectors_interface
    implicit none (type, external)

    ! Module interface
    private
    public :: initialize_dense_eigenvectors
contains

    subroutine initialize_dense_eigenvectors (initial_submatrix_limit, csf_count, initial_vector_count, trial_basis, &
        & packed_hamiltonian)

        ! Module dependencies
        use, intrinsic :: iso_fortran_env, only: real64
        use array_memory_management, only: alloc, dalloc

        ! Procedure interfaces
        use blas_lapack_interfaces, only: dcopy, dspevx

        ! Module dependencies
        use real_vector_initialization, only: initialize_real_vector
        implicit none (type, external)

        ! Arguments
        integer, intent(in):: initial_submatrix_limit, csf_count, initial_vector_count
        real(real64) :: trial_basis(*), packed_hamiltonian(*)

        ! Local declarations
        integer :: mpi_rank, mpi_process_count, lapack_status, initialization_status, initial_submatrix_order, &
            & packed_entry_index, computed_eigenvector_count, trial_vector_index
        real(real64), pointer :: packed_submatrix(:), trial_eigenvalues(:), submatrix_eigenvectors(:), real_workspace(:)
        integer, pointer :: integer_workspace(:), failed_eigenvector_indices(:)

        mpi_rank = 0
        mpi_process_count = 1

        initial_submatrix_order = min (initial_submatrix_limit, csf_count)

        call alloc (packed_submatrix, initial_submatrix_order*(initial_submatrix_order+1)/2, "AP", "initialize_dense_eigenvectors")
        call initialize_real_vector (initial_submatrix_order*(initial_submatrix_order+1)/2, 0.0_real64, packed_submatrix, 1)

        ! Get the upper left sub-matrix

        do packed_entry_index = 1, (initial_submatrix_order*(initial_submatrix_order+1))/2
            packed_submatrix(packed_entry_index) = packed_hamiltonian(packed_entry_index)
        end do

        call alloc (trial_eigenvalues,   initial_submatrix_order, "EIGVAL", "initialize_dense_eigenvectors")
        call alloc (submatrix_eigenvectors,   initial_submatrix_order*initial_vector_count, "VEC", "initialize_dense_eigenvectors")
        call alloc (real_workspace,  8*initial_submatrix_order,  "real_workspace", "initialize_dense_eigenvectors")
        call alloc (integer_workspace, 5*initial_submatrix_order,  "integer_workspace", "initialize_dense_eigenvectors")
        call alloc (failed_eigenvector_indices,     initial_submatrix_order,  "IFAIL", "initialize_dense_eigenvectors")

        ! Diagonalize the leading submatrix for the initial trial vectors.
        call dspevx ("Vectors also","In a range","Upper triangular",      &
            &          initial_submatrix_order,packed_submatrix,-1.0_real64,-1.0_real64,1,initial_vector_count,0.0_real64, &
            &          computed_eigenvector_count,trial_eigenvalues,submatrix_eigenvectors,initial_submatrix_order, &
                & real_workspace,integer_workspace,failed_eigenvector_indices,lapack_status)
        initialization_status = -abs (lapack_status)

        call initialize_real_vector (csf_count*initial_vector_count, 0.0_real64, trial_basis, 1)

        ! Embed the trial vectors in the full CSF basis.

        do trial_vector_index = 1, initial_vector_count
            call dcopy (initial_submatrix_order, &
                & submatrix_eigenvectors(initial_submatrix_order*(trial_vector_index-1)+1:initial_submatrix_order*( &
                & trial_vector_index-1)+(initial_submatrix_order)),1, trial_basis(csf_count*(trial_vector_index-1)+1), 1)
        end do

        call dcopy (initial_vector_count, trial_eigenvalues, 1, trial_basis(initial_vector_count*csf_count+1), 1)

        call dalloc (packed_submatrix, "AP", "initialize_dense_eigenvectors")
        call dalloc (trial_eigenvalues, "EIGVAL", "initialize_dense_eigenvectors")
        call dalloc (submatrix_eigenvectors, "VEC", "initialize_dense_eigenvectors")
        call dalloc (real_workspace, "real_workspace", "initialize_dense_eigenvectors")
        call dalloc (integer_workspace, "integer_workspace", "initialize_dense_eigenvectors")
        call dalloc (failed_eigenvector_indices, "IFAIL", "initialize_dense_eigenvectors")

        return
    end subroutine initialize_dense_eigenvectors
end module initialize_dense_eigenvectors_interface
