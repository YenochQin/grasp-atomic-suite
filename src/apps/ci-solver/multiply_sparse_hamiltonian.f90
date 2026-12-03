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

        ! Procedure interfaces
        use reduce_sparse_matrix_product_interface, only: reduce_sparse_matrix_product
        implicit none (type, external)

        ! Arguments
        integer, intent(in) :: n
        integer, intent(in) :: m
        real(real64), intent(in) :: b(n, m)
        real(real64), intent(inout) :: c(n, m)

        ! Local declarations
        integer :: mpi_rank, mpi_process_count, icol, iv
        integer(int64) :: ibeg, iend
        real(real64) :: diag, dl
        mpi_rank = 0
        mpi_process_count = 1

        ! Zero the result array before accumulating the symmetric product.

        c = 0.0_real64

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

        return
    end subroutine multiply_sparse_hamiltonian
end module multiply_sparse_hamiltonian_interface
