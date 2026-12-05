! C ABI for hashing files and locking access to calculation state.
module state_file_services
    use, intrinsic :: iso_c_binding, only: c_char, c_int, c_int8_t, c_int64_t, c_null_char
    implicit none (type, external)
    private
    public :: file_sha256, rci_header_sha256, lock_state_files, unlock_state_files

    public :: hash_block_rows, verify_block_rows, verify_block_payload

    abstract interface
        logical function verify_block_rows(path, header_bytes, offsets, entry_bytes, expected)
            import :: c_int64_t
            implicit none (type, external)
            character(*), intent(in) :: path, expected
            integer(c_int64_t), intent(in) :: header_bytes
            integer(c_int64_t), allocatable, intent(in) :: offsets(:)
            integer, intent(in) :: entry_bytes
        end function
    end interface

    interface
        integer(c_int) function file_sha256(path, digest) bind(c, name="grasp_file_sha256")
            import :: c_char, c_int
            implicit none (type, external)
            character(kind=c_char), intent(in) :: path(*)
            character(kind=c_char), intent(out) :: digest(64)
        end function
        integer(c_int) function rci_header_sha256(path, digest) bind(c, name="grasp_rci_header_sha256")
            import :: c_char, c_int
            implicit none (type, external)
            character(kind=c_char), intent(in) :: path(*)
            character(kind=c_char), intent(out) :: digest(64)
        end function
        integer(c_int) function hash_block_rows(path, header_bytes, offsets, rows, entry_bytes, owners, owner, digests, whole) &
                bind(c, name="grasp_hash_block_rows")
            import :: c_char, c_int, c_int8_t, c_int64_t
            implicit none (type, external)
            character(kind=c_char), intent(in) :: path(*)
            integer(c_int64_t), value :: header_bytes
            integer(c_int64_t), intent(in) :: offsets(*)
            integer(c_int), value :: rows, entry_bytes, owners, owner
            integer(c_int8_t), intent(out) :: digests(*)
            character(kind=c_char), intent(out) :: whole(64)
        end function
        integer(c_int) function lock_state_files(path, writing) bind(c, name="grasp_lock_state_files")
            import :: c_char, c_int
            implicit none (type, external)
            character(kind=c_char), intent(in) :: path(*)
            integer(c_int), value :: writing
        end function
        subroutine unlock_state_files(lock) bind(c, name="grasp_unlock_state_files")
            import :: c_int
            implicit none (type, external)
            integer(c_int), value :: lock
        end subroutine
    end interface
contains
    ! All MPI participants call the verifier, even when a local header or checksum is invalid.
    logical function verify_block_payload(path, header_valid, position, offsets, entry_bytes, verify_rows) result(valid)
        character(*), intent(in) :: path
        logical, intent(in) :: header_valid
        integer(c_int64_t), intent(in) :: position
        integer(c_int64_t), allocatable, intent(in) :: offsets(:)
        integer, intent(in) :: entry_bytes
        procedure(verify_block_rows), optional :: verify_rows
        character(64) :: expected_digest, computed_digest

        expected_digest = ""
        if (header_valid) expected_digest = block_checksum(path)
        valid = .false.
        if (present(verify_rows)) then
            valid = verify_rows(path//".bin", position-1, offsets, entry_bytes, expected_digest)
        else if (expected_digest /= "") then
            if (file_sha256(path//".bin"//c_null_char, computed_digest) == 0) valid = computed_digest == expected_digest
        end if
    end function

    function block_checksum(path) result(stored_digest)
        character(*), intent(in) :: path
        character(64) :: stored_digest
        integer :: checksum_input_unit, checksum_io_status
        stored_digest = ""
        open(newunit=checksum_input_unit,file=path//".sha256",action="read",status="old",iostat=checksum_io_status)
        if (checksum_io_status /= 0) return
        read(checksum_input_unit,'(a)',iostat=checksum_io_status) stored_digest
        close(checksum_input_unit)
        if (checksum_io_status /= 0) stored_digest = ""
        if (verify(stored_digest,"0123456789abcdef") /= 0) stored_digest = ""
    end function
end module state_file_services
