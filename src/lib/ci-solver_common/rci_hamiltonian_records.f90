! Print sparse Hamiltonian entries from a positioned serial restart block to the debug stream.
module rci_hamiltonian_records
    implicit none (type, external)

    ! Module interface
    private
    public :: write_hamiltonian_records
contains

    ! The caller positions the unit at the first row of a complete serial block.
    subroutine write_hamiltonian_records(restart_matrix_unit)
        ! Module dependencies
        use debug_output_settings, only: angular_debug_unit, ensure_debug_output
        use, intrinsic :: iso_fortran_env, only: real64
        use sparse_hamiltonian_storage, only: hamiltonian_values, matrix_partner_indices
        use orbital_csf_basis, only: csf_count
        use integer_format, only: format_integer
        implicit none (type, external)

        ! Arguments
        integer, intent(in) :: restart_matrix_unit

        ! Local declarations
        integer      :: csf_index, row_nonzero_count, matrix_entry_index, row_label_length, column_label_length
        real(real64) :: elsto
        character    :: cir*8, cic*8

        do csf_index = 1, csf_count
            read (restart_matrix_unit) row_nonzero_count, elsto, (hamiltonian_values(matrix_entry_index),matrix_entry_index=1, &
                row_nonzero_count), (matrix_partner_indices(matrix_entry_index),matrix_entry_index=1,row_nonzero_count)
            do matrix_entry_index = 1, row_nonzero_count
                call format_integer (matrix_partner_indices(matrix_entry_index), cir, row_label_length)
                call format_integer (csf_index, cic, column_label_length)
                call ensure_debug_output()
                write (angular_debug_unit, '(" H (",a,",",a,") = ",1p,1d19.12)') cir(1:row_label_length), &
                    cic(1:column_label_length), &
                    & hamiltonian_values(matrix_entry_index)
            end do
        end do
        return
    end subroutine write_hamiltonian_records
end module rci_hamiltonian_records
