! Authenticate a shared package once and independently verify each worker's local row data.
module mpi_reuse_checksum
    use iso_c_binding, only: c_null_char
    use iso_fortran_env, only: int8, int64
    use mpi_state, only: mpi_bcast, mpi_byte, mpi_character, mpi_comm_world, mpi_process_count, mpi_rank, mpi_scatter
    use state_file_services, only: hash_block_rows
    implicit none (type, external)
    private
    public :: verify_mpi_block_rows
contains
    logical function verify_mpi_block_rows(path, header_bytes, offsets, entry_bytes, expected) result(valid)
        character(*), intent(in) :: path, expected
        integer(int64), intent(in) :: header_bytes
        integer(int64), allocatable, intent(in) :: offsets(:)
        integer, intent(in) :: entry_bytes
        integer(int8), allocatable :: owner_digests(:,:)
        integer(int8) :: expected_owner(32), actual_owner(32)
        character(64) :: verified_checksum, actual
        integer :: status, mpi_status

        valid = .false.
        verified_checksum = ""
        allocate(owner_digests(32,merge(mpi_process_count,1,mpi_rank == 0)))
        if (mpi_rank == 0 .and. expected /= "" .and. allocated(offsets)) then
            status = hash_block_rows(path//c_null_char, header_bytes, offsets, size(offsets)-1, entry_bytes, &
                mpi_process_count, -1, owner_digests, actual)
            if (status == 0) then
                if (actual == expected) verified_checksum = actual
            end if
        end if
        call mpi_bcast(verified_checksum, len(verified_checksum), mpi_character, 0, mpi_comm_world, mpi_status)
        if (verified_checksum == "") return
        call mpi_scatter(owner_digests, 32, mpi_byte, expected_owner, 32, mpi_byte, 0, mpi_comm_world, mpi_status)
        if (verified_checksum /= expected .or. .not. allocated(offsets)) return
        valid = mpi_rank == 0
        if (valid) return
        status = hash_block_rows(path//c_null_char, header_bytes, offsets, size(offsets)-1, entry_bytes, &
            mpi_process_count, mpi_rank, actual_owner, actual)
        if (status == 0) valid = all(actual_owner == expected_owner)
    end function
end module mpi_reuse_checksum
