program check_biorthogonal_origin_exponents
    use, intrinsic :: iso_fortran_env, only: real64
    use atomic_calculation_state, only: nuclear_charge, speed_of_light_au, working_tolerance
    use biorthogonal_final_wavefunction_input, only: read_final_radial_wavefunctions
    use biorthogonal_initial_wavefunction_input, only: read_initial_radial_wavefunctions
    use biorthogonal_orbital_sets, only: initial_orbital_count, final_orbital_count, initial_orbital_kappa, final_orbital_kappa, &
        initial_orbital_principal_n, final_orbital_principal_n, initial_orbital_symmetry_labels, final_orbital_symmetry_labels, &
        initial_orbital_origin_exponents, final_orbital_origin_exponents
    use biorthogonal_subshell_layout, only: kappa_group_count, initial_orbital_counts_by_group, final_orbital_counts_by_group, &
        initial_orbitals_by_group, final_orbitals_by_group
    use debug_output_settings, only: rmcdhf_debug_flags
    use nuclear_model_parameters_state, only: nuclear_model_parameter_count
    use radial_grid_setup, only: initialize_radial_grid
    use radial_grid_state, only: radial_grid, radial_point_count, radial_grid_scale, transformed_grid_step, asymptotic_grid_step
    use radial_stencil_weights, only: initialize_radial_stencil_weights
    use radial_wavefunction_format, only: write_radial_orbital_set
    use radial_wavefunctions, only: initial_radial_large_components, initial_radial_small_components, &
        final_radial_large_components, final_radial_small_components, initial_orbital_last_grid_index, &
        final_orbital_last_grid_index, initial_orbital_origin_parameters, final_orbital_origin_parameters
    implicit none (type, external)

    integer, parameter :: orbital_count = 2, source_points = 24
    integer, parameter :: principal_n(orbital_count) = [1, 3], kappa(orbital_count) = [-1, 2]
    integer, parameter :: point_counts(orbital_count) = [source_points, source_points-4]
    real(real64), parameter :: origins(orbital_count) = [1.0_real64, 2.0_real64]
    real(real64) :: large_components(source_points,orbital_count), expected(orbital_count)
    integer :: unit, model

    rmcdhf_debug_flags = .false.
    nuclear_charge = 20.0_real64
    speed_of_light_au = 137.0_real64
    working_tolerance = 1.0e-8_real64
    radial_point_count = 40
    radial_grid_scale = 0.01_real64
    transformed_grid_step = 0.05_real64
    asymptotic_grid_step = 0.0_real64
    call initialize_radial_stencil_weights
    call initialize_radial_grid
    large_components(:,1) = radial_grid(:source_points)
    large_components(:,2) = radial_grid(:source_points)**2
    open(newunit=unit, file="origin.wfn", access="stream", form="unformatted", status="replace")
    call write_radial_orbital_set(unit, orbital_count, principal_n, kappa, [-1.0_real64, -0.5_real64], &
        point_counts, origins, &
        large_components, 0.1_real64*large_components, radial_grid(:source_points))
    close(unit)
    ! Read one file in basis order and the other in reverse record order.
    open(newunit=unit, file="reverse.wfn", access="stream", form="unformatted", status="replace")
    call write_radial_orbital_set(unit, orbital_count, principal_n(2:1:-1), kappa(2:1:-1), [-0.5_real64, -1.0_real64], &
        point_counts(2:1:-1), origins(2:1:-1), &
        large_components(:,2:1:-1), 0.1_real64*large_components(:,2:1:-1), radial_grid(:source_points))
    close(unit)

    initial_orbital_count = orbital_count
    final_orbital_count = orbital_count
    initial_orbital_kappa(:orbital_count) = kappa
    final_orbital_kappa(:orbital_count) = kappa
    initial_orbital_principal_n(:orbital_count) = principal_n
    final_orbital_principal_n(:orbital_count) = principal_n
    initial_orbital_symmetry_labels(:orbital_count) = ["s ", "d-"]
    final_orbital_symmetry_labels(:orbital_count) = ["s ", "d-"]
    kappa_group_count = orbital_count
    initial_orbital_counts_by_group(:kappa_group_count) = 1
    final_orbital_counts_by_group(:kappa_group_count) = 1
    initial_orbitals_by_group(:kappa_group_count,1) = [1, 2]
    final_orbitals_by_group(:kappa_group_count,1) = [1, 2]

    do model = 0, 2, 2
        nuclear_model_parameter_count = model
        expected = real(abs(kappa), real64)
        if (model == 0) expected = sqrt(expected**2 - (nuclear_charge/speed_of_light_au)**2)
        call read_initial_radial_wavefunctions("origin", 0)
        call read_final_radial_wavefunctions("reverse", 0)
        if (.not. all(initial_orbital_origin_exponents(:orbital_count) == expected)) error stop "Incorrect initial exponents"
        if (.not. all(final_orbital_origin_exponents(:orbital_count) == expected)) error stop "Incorrect final exponents"
        if (any(initial_orbital_origin_parameters(:orbital_count) /= origins)) error stop "Incorrect initial origins"
        if (any(final_orbital_origin_parameters(:orbital_count) /= origins)) error stop "Incorrect final origins"
        if (any(initial_orbital_last_grid_index(:orbital_count) /= point_counts)) error stop "Incorrect initial extent"
        if (any(final_orbital_last_grid_index(:orbital_count) /= point_counts)) error stop "Incorrect final extent"
        deallocate(initial_radial_large_components, initial_radial_small_components, &
            final_radial_large_components, final_radial_small_components)
    end do
end program check_biorthogonal_origin_exponents
