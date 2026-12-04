! Provide MPI option broadcasts, density reductions, and error handling for rdensity_mpi.
! MPI processes isolate the mutable angular-library module state.
module density_parallel
    ! Module dependencies
    use, intrinsic :: iso_fortran_env, only: int64, real64
    use mpi_f08, only: mpi_bcast, mpi_character, mpi_comm_world, mpi_count_kind, mpi_integer, &
        mpi_double_precision, mpi_in_place, mpi_reduce, mpi_success, mpi_sum
    use mpi_element_counts, only: checked_mpi_count
    use mpi_nucleus_input, only: read_nucleus_data => read_mpi_nucleus_data
    use mpi_io_errors, only: density_abort => abort_input_mpi
    use mpi_shared_csf_descriptors, only: release_shared_csf
    use mpi_utilities, only: start_mpi_application, finish_mpi_application
    use program_banners, only: rdensity_startup
    use mpi_state, only: mpi_rank, mpi_process_count, processor_name, processor_name_length
    implicit none (type, external)

    ! Module interface
    private
    public :: mpi_rank, mpi_process_count, parallel_start, parallel_finish
    public :: broadcast_options, sum_density, density_fail, density_abort
    public :: load_density_basis, read_nucleus_data

    ! Module state
    integer(int64) :: start_clock_count
contains
    subroutine load_density_basis(state_name, core_subshell_count)
        ! Module dependencies
        use mpi_csf_basis_input, only: load_csf_basis_mpi

        ! Arguments
        character(len=*), intent(in) :: state_name
        integer, intent(out) :: core_subshell_count

        call load_csf_basis_mpi(state_name, core_subshell_count)
    end subroutine load_density_basis

    subroutine parallel_start
        call start_mpi_application(mpi_rank, mpi_process_count, processor_name, processor_name_length, start_clock_count, &
            "RDENSITY_MPI", "MPI density and natural orbitals", &
            "nucleus.nml, descriptor Parquet/header, name.wfn, name.mix/name.cimix", &
            "name.{mcdhf,ci}.natural-orbitals, name.(ci)density", .true., startup=rdensity_startup)
    end subroutine parallel_start

    subroutine parallel_finish
        call release_shared_csf()
        call finish_mpi_application(mpi_rank, start_clock_count, "RDENSITY_MPI")
    end subroutine parallel_finish

    subroutine broadcast_options(state_name, mixing_file_kind, nondefault_options_flag, orbital_ordering, input_status)
        ! Arguments
        character(*), intent(inout) :: state_name
        integer, intent(inout) :: mixing_file_kind, nondefault_options_flag, orbital_ordering, input_status

        ! Local declarations
        integer :: mpi_return_code
        call mpi_bcast(state_name, len(state_name), mpi_character, 0, mpi_comm_world, mpi_return_code)
        call mpi_bcast(mixing_file_kind, 1, mpi_integer, 0, mpi_comm_world, mpi_return_code)
        call mpi_bcast(nondefault_options_flag, 1, mpi_integer, 0, mpi_comm_world, mpi_return_code)
        call mpi_bcast(orbital_ordering, 1, mpi_integer, 0, mpi_comm_world, mpi_return_code)
        call mpi_bcast(input_status, 1, mpi_integer, 0, mpi_comm_world, mpi_return_code)
    end subroutine broadcast_options

    subroutine sum_density(level_density_matrix)
        ! Arguments
        real(real64), contiguous, intent(inout) :: level_density_matrix(:,:)

        ! Local declarations
        integer :: matrix_element_count, mpi_return_code
        real(real64) :: unused_receive_buffer(1)

        matrix_element_count = checked_mpi_count(size(level_density_matrix,kind=mpi_count_kind), "RDENSITY matrix reduction")
        if (mpi_rank == 0) then
            call mpi_reduce(mpi_in_place, level_density_matrix, matrix_element_count, mpi_double_precision, mpi_sum, 0, &
                mpi_comm_world, mpi_return_code)
        else
            ! MPI ignores the receive buffer on workers, including ranks with no CSF columns.
            call mpi_reduce(level_density_matrix, unused_receive_buffer, matrix_element_count, mpi_double_precision, mpi_sum, 0, &
                mpi_comm_world, mpi_return_code)
        end if
        if (mpi_return_code /= mpi_success) call density_fail("Density matrix reduction failed")
    end subroutine sum_density

    subroutine density_fail(message)
        ! Arguments
        character(*), intent(in) :: message

        write(*,*) "RDENSITY rank ", mpi_rank, ": ", message
        call density_abort()
        error stop 1
    end subroutine density_fail
end module density_parallel
