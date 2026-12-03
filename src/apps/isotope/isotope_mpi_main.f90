! Calculate the electronic isotope-shift factors across MPI ranks.
program isotope_mpi_main
    ! Module dependencies
    use, intrinsic :: iso_fortran_env, only: int64, real64
    use nucleus_data_format, only: nucleus_data_filename
    use calculation_input_defaults, only: nondefault_options_flag
    use standard_io_units, only: stderr_unit
    use debug_output_settings,         only: matrix_element_screening_cutoff
    use mpi_state, only: mpi_bcast, mpi_character, mpi_comm_world, mpi_error_code, mpi_finalize, mpi_integer, &
        mpi_process_count, mpi_rank, processor_name, processor_name_length
    use calculation_state_files, only: state_name_length, read_state_name, property_state_arguments
    use yes_no_input, only: read_yes_no

    ! Procedure interfaces
    use configure_debug_output_interface, only: configure_debug_output

    ! Module dependencies
    use machine_constants, only: initialize_machine_constants
    use physical_constants, only: initialize_physical_constants

    ! Procedure interfaces
    use open_summary_file_interface, only: open_summary_file

    ! Module dependencies
    use mpi_csf_basis_input, only: load_csf_basis_mpi
    use mpi_nucleus_input, only: read_mpi_nucleus_data

    ! Procedure interfaces
    use read_mixing_blocks_interface, only: read_mixing_blocks
    use prepare_isotope_calculation_interface, only: prepare_isotope_calculation

    ! Module dependencies
    use log_factorial_table, only: initialize_log_factorial_table

    ! Procedure interfaces
    use calculate_isotope_shifts_mpi_interface, only: calculate_isotope_shifts_mpi

    ! Module dependencies
    use mpi_utilities, only: finish_mpi_application
    use program_banners, only: isotope_shift_banner
    use mpi_utilities, only: start_mpi_application
    use mpi_io_errors, only: abort_input_mpi
    implicit none (type, external)
    integer :: input_status, mixing_file_kind, unused_core_subshell_count
    integer(int64) :: start_clock_count
    logical :: yes, use_args
    character(state_name_length+1) :: name

    call start_mpi_application(mpi_rank, mpi_process_count, processor_name, processor_name_length, start_clock_count, &
        "ISOTOPE_MPI", "This is the MPI RIS program", &
        "nucleus.nml, descriptor Parquet/header, name.mix/name.cimix, name.wfn", &
        "name.mcdhf.isotope-shift or name.ci.isotope-shift", .true., banner=isotope_shift_banner)

    name = " "
    mixing_file_kind = 1
    nondefault_options_flag = 0
    use_args = .false.
    matrix_element_screening_cutoff = 1.0e-10_real64

    if (mpi_rank == 0) then
        use_args = command_argument_count() > 0
        if (use_args) then
            call property_state_arguments("isotope_mpi", name, mixing_file_kind, input_status)
            if (input_status /= 0) nondefault_options_flag = -input_status
        end if
        if (.not.use_args .and. nondefault_options_flag == 0) then
            write (stderr_unit, *)
            write (stderr_unit, *) "Default settings?"
            yes = read_yes_no()
            write (stderr_unit, *)
            if (yes) then
                nondefault_options_flag = 0
            else
                nondefault_options_flag = 1
                write (stderr_unit, *) "ISOTOPE_MPI currently supports default settings only."
            end if
        end if

        if (nondefault_options_flag == 0 .and. .not.use_args) then
            call read_state_name(name, status=input_status)
            if (input_status /= 0) then
                nondefault_options_flag = -input_status
            else
                write (stderr_unit, *)
                write (stderr_unit, *) "Mixing coefficients from a CI calc.?"
                yes = read_yes_no ()
                if (yes) then
                    mixing_file_kind = 0
                else
                    mixing_file_kind = 1
                end if
                write (stderr_unit, *)
            end if
        end if
    end if

    call mpi_bcast(nondefault_options_flag, 1, mpi_integer, 0, mpi_comm_world, mpi_error_code)
    if (nondefault_options_flag /= 0) then
        call mpi_finalize(mpi_error_code)
        if (nondefault_options_flag == -2) stop 2
        stop
    end if
    call mpi_bcast(name, len(name), mpi_character, 0, mpi_comm_world, mpi_error_code)
    call mpi_bcast(mixing_file_kind, 1, mpi_integer, 0, mpi_comm_world, mpi_error_code)

    call configure_debug_output
    call initialize_machine_constants
    call initialize_physical_constants
    call load_csf_basis_mpi(name,unused_core_subshell_count)
    call read_mpi_nucleus_data(nucleus_data_filename)
    call prepare_isotope_calculation(name)
    call read_mixing_blocks(name,mixing_file_kind,abort_input_mpi)
    if (mpi_rank == 0) call open_summary_file(name,mixing_file_kind)
    call initialize_log_factorial_table
    call calculate_isotope_shifts_mpi(name)

    call finish_mpi_application(mpi_rank, start_clock_count, "ISOTOPE_MPI")
    stop
end program isotope_mpi_main
