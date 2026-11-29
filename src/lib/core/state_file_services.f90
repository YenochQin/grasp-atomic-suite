! C ABI for hashing files and locking access to calculation state.
module state_file_services
    use, intrinsic :: iso_c_binding, only: c_char, c_int
    implicit none (type, external)
    private
    public :: file_sha256, lock_state_files, unlock_state_files

    interface
        integer(c_int) function file_sha256(path, digest) bind(c, name="grasp_file_sha256")
            import :: c_char, c_int
            character(kind=c_char), intent(in) :: path(*)
            character(kind=c_char), intent(out) :: digest(64)
        end function
        integer(c_int) function lock_state_files(path, writing) bind(c, name="grasp_lock_state_files")
            import :: c_char, c_int
            character(kind=c_char), intent(in) :: path(*)
            integer(c_int), value :: writing
        end function
        subroutine unlock_state_files(lock) bind(c, name="grasp_unlock_state_files")
            import :: c_int
            integer(c_int), value :: lock
        end subroutine
    end interface
end module state_file_services
