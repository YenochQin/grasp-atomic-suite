! Own the active CSF descriptor arrays, with one copy per MPI shared-memory domain.
module mpi_shared_csf_descriptors
    use iso_c_binding, only: c_f_pointer, c_loc, c_ptr
    use iso_fortran_env, only: int8
    use mpi_f08
    use mpi_element_counts, only: max_mpi_count
    use mpi_io_errors, only: fail_input_io_mpi
    use csf_quantum_queries, only: bind_shared_csf_descriptors, clear_shared_csf_descriptors, shared_csf_occupations
    use grasp_parameters, only: max_orbitals, csf_angular_code_count
    implicit none (type, external)

    private
    public :: allocate_shared_csf, publish_shared_csf, release_shared_csf

    type, public :: shared_csf_pool
        integer :: csf_count = 0
        character(len=64) :: basis_ids(2) = ""
        integer, allocatable :: block_ends(:)
        integer(int8), pointer, contiguous :: occupations(:,:) => null()
        integer(int8), pointer, contiguous :: subshell_codes(:,:,:) => null()
        integer(int8), pointer, contiguous :: angular_codes(:,:) => null()
        type(mpi_comm), private :: shared_comm = mpi_comm_null, leader_comm = mpi_comm_null
        type(mpi_win), private :: descriptor_window = mpi_win_null
        integer(int8), pointer, contiguous, private :: descriptor_bytes(:) => null()
    contains
        procedure :: allocate => allocate_pool
        procedure :: bind => bind_pool
        procedure :: publish => publish_pool
        procedure :: release => release_pool
    end type shared_csf_pool

    type(shared_csf_pool), asynchronous :: default_pool
contains

    subroutine allocate_shared_csf(csf_count, occupation_only)
        integer, intent(in) :: csf_count
        logical, optional, intent(in) :: occupation_only

        call default_pool%allocate(csf_count, occupation_only)
        call default_pool%bind()
    end subroutine allocate_shared_csf

    subroutine publish_shared_csf()
        call default_pool%publish()
    end subroutine publish_shared_csf

    subroutine release_shared_csf()
        call default_pool%release()
    end subroutine release_shared_csf

    ! All world ranks participate. The caller fills the pool on rank zero before publication.
    subroutine allocate_pool(pool, csf_count, occupation_only)
        class(shared_csf_pool), asynchronous, intent(inout) :: pool
        integer, intent(in) :: csf_count
        logical, optional, intent(in) :: occupation_only

        integer :: world_rank, local_rank, local_rank_count, leader_color, status, displacement_unit
        integer(mpi_address_kind) :: occupation_bytes, subshell_bytes, total_bytes, local_bytes, mapped_bytes, memory_model
        logical :: with_coupling, has_memory_model
        type(c_ptr) :: local_address, pool_address

        if (associated(pool%descriptor_bytes) .or. csf_count < 1) &
            call fail_input_io_mpi(0, 0, "Invalid shared CSF allocation")
        with_coupling = .true.
        if (present(occupation_only)) with_coupling = .not. occupation_only
        occupation_bytes = int(max_orbitals,mpi_address_kind)*csf_count
        subshell_bytes = 3*occupation_bytes
        total_bytes = occupation_bytes
        if (with_coupling) total_bytes = occupation_bytes + subshell_bytes + int(csf_angular_code_count,mpi_address_kind)*csf_count

        call MPI_Comm_rank(mpi_comm_world, world_rank, status)
        call check_status(status, "get world rank")
        call MPI_Comm_split_type(mpi_comm_world, mpi_comm_type_shared, world_rank, mpi_info_null, pool%shared_comm, status)
        call check_status(status, "split shared-memory domains")
        call MPI_Comm_rank(pool%shared_comm, local_rank, status)
        call check_status(status, "get shared-memory rank")
        call MPI_Comm_size(pool%shared_comm, local_rank_count, status)
        call check_status(status, "get shared-memory rank count")
        leader_color = merge(0, mpi_undefined, local_rank == 0)
        call MPI_Comm_split(mpi_comm_world, leader_color, world_rank, pool%leader_comm, status)
        call check_status(status, "split shared-memory leaders")

        if (local_rank_count == 1) then
            allocate(pool%descriptor_bytes(total_bytes), stat=status)
            call check_status(status, "allocate local CSF arrays")
        else
            local_bytes = merge(total_bytes, 0_mpi_address_kind, local_rank == 0)
            call MPI_Win_allocate_shared(local_bytes, 1, mpi_info_null, pool%shared_comm, &
                local_address, pool%descriptor_window, status)
            call check_status(status, "allocate shared CSF window")
            call MPI_Win_get_attr(pool%descriptor_window, mpi_win_model, memory_model, has_memory_model, status)
            call check_status(status, "check shared CSF window memory model")
            if (.not. has_memory_model) call fail_input_io_mpi(0, 0, "Missing shared CSF window memory model")
            if (memory_model /= mpi_win_unified) call fail_input_io_mpi(0, 0, "Shared CSF window requires unified memory")
            call MPI_Win_shared_query(pool%descriptor_window, 0, mapped_bytes, displacement_unit, pool_address, status)
            call check_status(status, "map shared CSF window")
            if (mapped_bytes < total_bytes) call fail_input_io_mpi(0, 0, "Shared CSF window is too small")
            call c_f_pointer(pool_address, pool%descriptor_bytes, [total_bytes])
            call MPI_Win_lock_all(0, pool%descriptor_window, status)
            call check_status(status, "open shared CSF window epoch")
        end if

        call c_f_pointer(c_loc(pool%descriptor_bytes(1)), pool%occupations, [max_orbitals,csf_count])
        if (with_coupling) then
            call c_f_pointer(c_loc(pool%descriptor_bytes(occupation_bytes+1)), pool%subshell_codes, [max_orbitals,3,csf_count])
            call c_f_pointer(c_loc(pool%descriptor_bytes(occupation_bytes+subshell_bytes+1)), pool%angular_codes, &
                [csf_angular_code_count,csf_count])
        end if
        pool%csf_count = csf_count
    end subroutine allocate_pool

    subroutine bind_pool(pool)
        class(shared_csf_pool), intent(in) :: pool

        if (.not. associated(pool%occupations)) call fail_input_io_mpi(0, 0, "Cannot bind an empty CSF pool")
        call bind_shared_csf_descriptors(pool%occupations, pool%subshell_codes, pool%angular_codes)
    end subroutine bind_pool

    ! Broadcast only between domain leaders, then publish the bytes to local readers.
    subroutine publish_pool(pool)
        class(shared_csf_pool), asynchronous, intent(inout) :: pool
        integer :: status
        integer(mpi_address_kind) :: first_byte, last_byte, total_bytes

        if (pool%leader_comm /= mpi_comm_null) then
            total_bytes = size(pool%descriptor_bytes,kind=mpi_address_kind)
            first_byte = 1
            do while (first_byte <= total_bytes)
                last_byte = min(total_bytes, first_byte+int(max_mpi_count,mpi_address_kind)-1)
                call MPI_Bcast(pool%descriptor_bytes(first_byte:last_byte), int(last_byte-first_byte+1), mpi_integer1, &
                    0, pool%leader_comm, status)
                call check_status(status, "broadcast shared CSF data between domains")
                first_byte = last_byte+1
            end do
        end if
        if (pool%descriptor_window /= mpi_win_null) then
            call MPI_F_sync_reg(pool%descriptor_bytes)
            call MPI_Win_sync(pool%descriptor_window, status)
            call check_status(status, "publish shared CSF stores")
            call MPI_Barrier(pool%shared_comm, status)
            call check_status(status, "wait for shared CSF publication")
            call MPI_Win_sync(pool%descriptor_window, status)
            call check_status(status, "refresh shared CSF loads")
            call MPI_F_sync_reg(pool%descriptor_bytes)
        end if
    end subroutine publish_pool

    subroutine release_pool(pool)
        class(shared_csf_pool), asynchronous, intent(inout) :: pool
        integer :: status

        if (.not. associated(pool%descriptor_bytes)) return
        if (associated(shared_csf_occupations, pool%occupations)) call clear_shared_csf_descriptors()
        nullify(pool%occupations, pool%subshell_codes, pool%angular_codes)
        if (pool%descriptor_window /= mpi_win_null) then
            call MPI_F_sync_reg(pool%descriptor_bytes)
            call MPI_Win_sync(pool%descriptor_window, status)
            call check_status(status, "finish shared CSF loads")
            call MPI_Barrier(pool%shared_comm, status)
            call check_status(status, "wait for shared CSF readers")
            call MPI_Win_unlock_all(pool%descriptor_window, status)
            call check_status(status, "close shared CSF window epoch")
            call MPI_Win_free(pool%descriptor_window, status)
            call check_status(status, "free shared CSF window")
            nullify(pool%descriptor_bytes)
        else
            deallocate(pool%descriptor_bytes)
        end if
        if (pool%leader_comm /= mpi_comm_null) then
            call MPI_Comm_free(pool%leader_comm, status)
            call check_status(status, "free shared CSF leader communicator")
        end if
        call MPI_Comm_free(pool%shared_comm, status)
        call check_status(status, "free shared CSF domain communicator")
        if (allocated(pool%block_ends)) deallocate(pool%block_ends)
        pool%csf_count = 0
        pool%basis_ids = ""
    end subroutine release_pool

    subroutine check_status(status, operation)
        integer, intent(in) :: status
        character(*), intent(in) :: operation

        if (status /= mpi_success) call fail_input_io_mpi(status, 0, operation)
    end subroutine check_status
end module mpi_shared_csf_descriptors
