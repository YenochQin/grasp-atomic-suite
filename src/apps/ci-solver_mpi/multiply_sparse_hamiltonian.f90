! Apply the stored sparse symmetric Hamiltonian to trial vectors.
module multiply_sparse_hamiltonian_interface
    implicit none (type, external)

    ! Module interface
    private
    public :: multiply_sparse_hamiltonian
contains

    ! Apply the stored lower triangle to every trial vector.
    subroutine multiply_sparse_hamiltonian(n, m, b, c)
        ! Module dependencies
        use, intrinsic :: iso_fortran_env, only: real64, int64
        use sparse_hamiltonian_storage,          only: hamiltonian_values
        use mpi_state, only: mpi_process_count, mpi_rank
        use real_vector_initialization, only: initialize_real_vector

        ! Procedure interfaces
        use reduce_sparse_matrix_product_interface, only: reduce_sparse_matrix_product

        ! Module dependencies
        use mpi_f08, only: mpi_count_kind
        use mpi_element_counts, only: checked_mpi_count
        use mpi_utilities, only: allreduce_mpi_real_sum
        implicit none (type, external)

        ! Arguments
        integer, intent(in) :: n
        integer, intent(in) :: m
        real(real64), intent(in) :: b(n, m)
        real(real64), intent(inout) :: c(n, m)

        ! Local declarations
        integer :: value_count
        integer :: icol, iv
        integer(int64) :: ibeg, iend
        real(real64) :: diag, dl

        ! Zero the result array before accumulating the symmetric product.

        value_count = checked_mpi_count(size(c,kind=mpi_count_kind), "multiply_sparse_hamiltonian")
        call initialize_real_vector (value_count, 0.0_real64, c, 1)

        ibeg = 1
        iend = 0
        do icol = mpi_rank + 1, n, mpi_process_count
            iend = iend + icol
            do iv = 1, m
                diag = c(icol,iv) + hamiltonian_values(iend)*b(icol,iv)
                call reduce_sparse_matrix_product (icol - 1, b(1:n,iv), c(1:n,iv), &
                    hamiltonian_values(ibeg:iend), b(icol,iv), dl)
                c(icol,iv) = diag + dl
            end do
            ibeg = iend + 1
        end do

        call allreduce_mpi_real_sum (c,value_count)

        return
    end subroutine multiply_sparse_hamiltonian
end module multiply_sparse_hamiltonian_interface
