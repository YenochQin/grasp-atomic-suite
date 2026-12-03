! Calculate electronic Landé factors and anomalous magnetic moment corrections for selected levels.
program gj
    ! Module dependencies
    use, intrinsic :: iso_fortran_env, only: int64, real64
    use nucleus_data_format, only: nucleus_data_filename
    use calculation_input_defaults, only: nondefault_options_flag
    use standard_io_units, only: stderr_unit
    use program_banners, only: g_factor_banner
    use run_timer, only: begin_run_timer, finish_run_timer
    use array_memory_management, only: alloc, dalloc
    use selected_level_indices,          only: active_level_count
    use compute_gj_only_interface, only: compute_gj_only

    ! Procedure interfaces
    use read_hyperfine_options_interface, only: read_hyperfine_options
    use read_mixing_blocks_interface, only: read_mixing_blocks

    ! Module dependencies
    use calculation_state_files, only: state_name_length, read_state_name
    use yes_no_input, only: read_yes_no
    use physical_constants, only: initialize_physical_constants
    use nucleus_data_input, only: read_nucleus_data
    use csf_basis_loader, only: load_angular_csf_basis

    ! Procedure interfaces
    use configure_debug_output_interface, only: configure_debug_output

    ! Module dependencies
    use machine_constants, only: initialize_machine_constants

    ! Procedure interfaces
    use write_lande_g_factors_interface, only: write_lande_g_factors

    ! Module dependencies
    use log_factorial_table, only: initialize_log_factorial_table
    implicit none (type, external)
    integer :: mixing_file_kind, unused_core_subshell_count
    logical :: use_default_settings
    logical :: read_ci_mixing
    real(real64), pointer :: diagonal_magnetic_elements(:), diagonal_anomalous_elements(:)
    character(state_name_length+1) :: state_name
    integer(int64) :: start_clock_count

    call begin_run_timer (start_clock_count, "GJ", log_unit=stderr_unit, banner=g_factor_banner)
    write (stderr_unit, *) "This is the serial Lande-factor program"
    write (stderr_unit, *) "Input files:  nucleus.nml, name_desc.parquet, name_header.toml, name.mix/name.cimix, name.wfn"
    write (stderr_unit, *) "Output files: name.gj or name.cigj"
    write (stderr_unit, *)
    write (stderr_unit, *) "Default settings?"
    use_default_settings = read_yes_no()
    write (stderr_unit, *)
    if (use_default_settings) then
        nondefault_options_flag = 0
    else
        nondefault_options_flag = 1
    end if
    call read_state_name(state_name)
    write (stderr_unit, *)
    write (stderr_unit, *) "Mixing coefficients from a CI calc.?"
    read_ci_mixing = read_yes_no()
    if (read_ci_mixing) then
        mixing_file_kind = 0
    else
        mixing_file_kind = 1
    end if
    call configure_debug_output("gj.dbg")
    call initialize_machine_constants
    call initialize_physical_constants
    call load_angular_csf_basis(state_name, unused_core_subshell_count)
    call read_nucleus_data(nucleus_data_filename)
    call read_hyperfine_options(state_name)
    call read_mixing_blocks(state_name, mixing_file_kind)
    call initialize_log_factorial_table
    call alloc(diagonal_magnetic_elements, active_level_count, "lande_g_factors", "GJ")
    call alloc(diagonal_anomalous_elements, active_level_count, "lande_g_factor_corrections", "GJ")
    call compute_gj_only(diagonal_magnetic_elements, diagonal_anomalous_elements)
    call write_lande_g_factors(state_name, mixing_file_kind, diagonal_magnetic_elements, diagonal_anomalous_elements)
    call dalloc(diagonal_magnetic_elements, "lande_g_factors", "GJ")
    call dalloc(diagonal_anomalous_elements, "lande_g_factor_corrections", "GJ")
    call finish_run_timer (start_clock_count, "GJ", log_unit=stderr_unit)
    stop
end program gj
