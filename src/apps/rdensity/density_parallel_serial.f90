! Provide the serial counterparts of the rdensity parallel operations.
module density_parallel
    use, intrinsic :: iso_fortran_env, only: int64
    use nucleus_data_input, only: read_nucleus_data
    use run_timer, only: begin_run_timer, finish_run_timer
    use program_banners, only: rdensity_startup
    implicit none (type, external)

    ! Module state
    integer :: mpi_rank = 0, mpi_process_count = 1
    integer(int64), private :: start_clock_count
contains
    subroutine load_density_basis(state_name, core_subshell_count)
        ! Module dependencies
        use csf_basis_loader, only: load_angular_csf_basis

        ! Arguments
        character(*), intent(in) :: state_name
        integer, intent(out) :: core_subshell_count

        call load_angular_csf_basis(state_name, core_subshell_count)
    end subroutine load_density_basis

    subroutine parallel_start
        call begin_run_timer (start_clock_count, "RDENSITY", startup=rdensity_startup)
    end subroutine parallel_start

    subroutine parallel_finish
        call finish_run_timer (start_clock_count, "RDENSITY")
    end subroutine parallel_finish

    subroutine broadcast_options(state_name, mixing_file_kind, nondefault_options_flag, orbital_ordering, input_status)
        ! Arguments
        character(*), intent(inout) :: state_name
        integer, intent(inout) :: mixing_file_kind, nondefault_options_flag, orbital_ordering, input_status
    end subroutine broadcast_options

    subroutine sum_density(level_density_matrix)
        ! Module dependencies
        use, intrinsic :: iso_fortran_env, only: real64

        ! Arguments
        real(real64), contiguous, intent(inout) :: level_density_matrix(:,:)
    end subroutine sum_density

    subroutine density_abort()
        error stop 1
    end subroutine density_abort

    subroutine density_fail(message)
        ! Arguments
        character(*), intent(in) :: message
        write(*,*) "RDENSITY: ", message
        error stop 1
    end subroutine density_fail
end module density_parallel
