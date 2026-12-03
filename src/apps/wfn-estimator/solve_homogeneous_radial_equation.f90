! Solve the homogeneous radial Dirac equation for the initial-orbital estimate.
module solve_homogeneous_radial_equation_interface
    implicit none (type, external)

    ! Module interface
    private
    public :: solve_homogeneous_radial_equation
contains

    ! Match inward and outward solutions in the potential tabulated in orbital_y_potential.
    subroutine solve_homogeneous_radial_equation(orbital_index, solve_failed)
        ! Module dependencies
        use, intrinsic :: iso_fortran_env, only: real64
        use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
        use atomic_calculation_state, only: working_tolerance, nuclear_charge, speed_of_light_au
        use radial_grid_state, only: radial_point_count, radial_grid_derivative
        use orbital_csf_basis, only: orbital_energy_parameters, orbital_kappa, orbital_principal_n
        use scf_radial_potentials, only: orbital_y_potential
        use radial_quadrature_workspace, only: radial_workspace_a, integration_last_index
        use radial_wavefunctions, only: orbital_last_grid_index, orbital_origin_parameters, radial_large_components, &
            radial_small_components
        use radial_dirac_coefficients, only: calculate_radial_dirac_coefficients
        use radial_origin_solution, only: solve_radial_origin

        ! Procedure interfaces
        use integrate_homogeneous_radial_segment_interface, only: integrate_homogeneous_radial_segment
        use integrate_radial_tail_interface, only: integrate_radial_tail

        ! Module dependencies
        use radial_node_count, only: count_radial_nodes
        use radial_quadrature, only: integrate_radial_grid
        implicit none (type, external)

        ! Arguments
        integer, intent(in) :: orbital_index
        logical , intent(out) :: solve_failed

        ! Local declarations
        integer :: principal_quantum_number, kappa, absolute_kappa, orbital_angular_momentum, &
            target_node_count, relativistic_radial_quantum_number, computed_node_count
        integer :: max_matching_iterations, matching_iteration_index, matching_grid_index, radial_equation_type, &
            segment_start_grid_index, tail_grid_index
        real(real64) :: radial_matching_tolerance, speed_of_light_squared, inverse_speed_of_light, &
            absolute_kappa_as_real, kappa_squared, charge_over_speed_of_light, coulomb_origin_exponent, &
            coulomb_energy_over_rest_energy, lower_binding_energy_bound, upper_binding_energy_bound, &
            orbital_energy_correction, trial_orbital_energy_parameter
        real(real64) :: small_component_origin_coefficient, outward_large_at_match, outward_small_at_match, &
            inward_large_at_match, inward_small_at_match, inward_solution_scale, first_oscillation_sign, &
            radial_norm_squared, small_component_matching_residual, normalization_factor

        data max_matching_iterations/ 75/
        ! Set the relative tolerance for matching the small component.
        radial_matching_tolerance = working_tolerance*0.1e00_real64
        ! The target node count of the large component is n - l - 1.
        principal_quantum_number = orbital_principal_n(orbital_index)
        kappa = orbital_kappa(orbital_index)
        absolute_kappa = abs(kappa)
        if (kappa < 0) then
            orbital_angular_momentum = absolute_kappa - 1
        else
            orbital_angular_momentum = absolute_kappa
        end if
        target_node_count = principal_quantum_number - orbital_angular_momentum - 1
        ! Bracket the positive binding energy using the outer and near-nucleus Coulomb limits.
        speed_of_light_squared = speed_of_light_au*speed_of_light_au
        inverse_speed_of_light = 1.0_real64/speed_of_light_au
        relativistic_radial_quantum_number = principal_quantum_number - absolute_kappa
        absolute_kappa_as_real = dble(absolute_kappa)
        kappa_squared = absolute_kappa_as_real*absolute_kappa_as_real
        charge_over_speed_of_light = orbital_y_potential(radial_point_count)*inverse_speed_of_light
        if (charge_over_speed_of_light < absolute_kappa_as_real) then
            coulomb_origin_exponent = sqrt(kappa_squared - charge_over_speed_of_light*charge_over_speed_of_light)
            coulomb_energy_over_rest_energy = 1.0_real64/sqrt(1.0_real64 + &
                (charge_over_speed_of_light/(coulomb_origin_exponent + relativistic_radial_quantum_number + 0.5_real64))**2)
            lower_binding_energy_bound = (1.0_real64 - coulomb_energy_over_rest_energy)*speed_of_light_squared
        else
            lower_binding_energy_bound = 0.25_real64*speed_of_light_squared/dble(principal_quantum_number*principal_quantum_number)
        end if
        charge_over_speed_of_light = nuclear_charge*inverse_speed_of_light
        if (charge_over_speed_of_light < absolute_kappa_as_real) then
            coulomb_origin_exponent = sqrt(kappa_squared - charge_over_speed_of_light*charge_over_speed_of_light)
            coulomb_energy_over_rest_energy = 1.0_real64/sqrt(1.0_real64 + &
                (charge_over_speed_of_light/(coulomb_origin_exponent + relativistic_radial_quantum_number))**2)
            orbital_energy_parameters(orbital_index) = (1.0_real64 - coulomb_energy_over_rest_energy)*speed_of_light_squared
        else
            orbital_energy_parameters(orbital_index) = speed_of_light_squared
        end if
        if (charge_over_speed_of_light < absolute_kappa_as_real) then
            coulomb_origin_exponent = sqrt(kappa_squared - charge_over_speed_of_light*charge_over_speed_of_light)
            coulomb_energy_over_rest_energy = 1.0_real64/sqrt(1.0_real64 + &
                (charge_over_speed_of_light/(coulomb_origin_exponent + relativistic_radial_quantum_number - 0.5_real64))**2)
            upper_binding_energy_bound = (1.0_real64 - coulomb_energy_over_rest_energy)*speed_of_light_squared
        else
            upper_binding_energy_bound = speed_of_light_squared + speed_of_light_squared
        end if
        orbital_energy_correction = 0.0_real64
        solve_failed = .false.
        matching_iteration_index = -1
        do
            matching_iteration_index = matching_iteration_index + 1
            if (matching_iteration_index > max_matching_iterations) then
                solve_failed = .true.
                return
            end if
            ! Use the midpoint when the proposed energy falls outside the bracket.
            trial_orbital_energy_parameter = orbital_energy_parameters(orbital_index) + orbital_energy_correction
            if (trial_orbital_energy_parameter > lower_binding_energy_bound .and. &
                trial_orbital_energy_parameter < upper_binding_energy_bound) then
                orbital_energy_parameters(orbital_index) = trial_orbital_energy_parameter
            else
                orbital_energy_parameters(orbital_index) = 0.5_real64*(lower_binding_energy_bound + upper_binding_energy_bound)
            end if
            ! The decaying bound-state tail requires a finite binding energy between 0 and 2c².
            if (.not.ieee_is_finite(orbital_energy_parameters(orbital_index)) .or. &
                orbital_energy_parameters(orbital_index)<=0.0_real64 .or. orbital_energy_parameters(orbital_index) &
                & >=2.0_real64*speed_of_light_squared) then
                solve_failed = .true.
                return
            end if
            ! Compute the Dirac coefficients and select the matching point.
            call calculate_radial_dirac_coefficients (orbital_index, matching_grid_index)
            radial_equation_type = 1
            call solve_radial_origin (orbital_index, radial_equation_type, orbital_origin_parameters(orbital_index), &
                & radial_large_components(:, &
                & orbital_index), small_component_origin_coefficient, &
                & radial_small_components(:,orbital_index))
            segment_start_grid_index = 6
            call integrate_homogeneous_radial_segment (orbital_index, segment_start_grid_index, matching_grid_index, &
                radial_large_components(:,orbital_index), radial_small_components(:,orbital_index))
            outward_large_at_match = radial_large_components(matching_grid_index,orbital_index)
            outward_small_at_match = radial_small_components(matching_grid_index,orbital_index)
            call integrate_radial_tail (orbital_index, radial_large_components(:,orbital_index), radial_small_components(:, &
                & orbital_index), matching_grid_index, integration_last_index)
            segment_start_grid_index = integration_last_index
            call integrate_homogeneous_radial_segment (orbital_index, segment_start_grid_index, matching_grid_index, &
                radial_large_components(:,orbital_index), radial_small_components(:,orbital_index))
            inward_large_at_match = radial_large_components(matching_grid_index,orbital_index)
            inward_small_at_match = radial_small_components(matching_grid_index,orbital_index)
            ! Scale the inward solution so the large components agree at the matching point.
            inward_solution_scale = outward_large_at_match/inward_large_at_match
            radial_large_components(matching_grid_index:radial_point_count,orbital_index) = &
                radial_large_components(matching_grid_index:radial_point_count,orbital_index)*inward_solution_scale
            radial_small_components(matching_grid_index:radial_point_count,orbital_index) = &
                radial_small_components(matching_grid_index:radial_point_count,orbital_index)*inward_solution_scale
            call count_radial_nodes (radial_large_components(:,orbital_index), integration_last_index, &
                computed_node_count, first_oscillation_sign)
            ! Update the energy bracket until the solution has the target node count.
            if (computed_node_count > target_node_count) then
                lower_binding_energy_bound = orbital_energy_parameters(orbital_index)
                orbital_energy_correction = 0.5_real64*(upper_binding_energy_bound - lower_binding_energy_bound)
                cycle
            else if (computed_node_count < target_node_count) then
                upper_binding_energy_bound = orbital_energy_parameters(orbital_index)
                orbital_energy_correction = -0.5_real64*(upper_binding_energy_bound - lower_binding_energy_bound)
                cycle
            end if
            ! Integrate P² + Q² over radius using the grid Jacobian.
            radial_workspace_a(1) = 0.0_real64
            radial_workspace_a(2:radial_point_count) = (radial_large_components(2:radial_point_count,orbital_index)**2+ &
                & radial_small_components(2:radial_point_count,orbital_index)**2)*radial_grid_derivative(2:radial_point_count)
            integration_last_index = radial_point_count
            call integrate_radial_grid (radial_norm_squared)
            if (.not.ieee_is_finite(radial_norm_squared) .or. radial_norm_squared<=0.0_real64) then
                solve_failed = .true.
                return
            end if
            ! Use the remaining small-component mismatch to correct the trial energy.
            inward_small_at_match = inward_small_at_match*inward_solution_scale
            small_component_matching_residual = inward_small_at_match - outward_small_at_match
            if (.not.ieee_is_finite(small_component_matching_residual) .or. &
                .not.ieee_is_finite(outward_small_at_match)) then
                solve_failed = .true.
                return
            end if
            if (abs(small_component_matching_residual) > radial_matching_tolerance*abs(outward_small_at_match)) then
                orbital_energy_correction = speed_of_light_au*radial_large_components(matching_grid_index,orbital_index)* &
                    & small_component_matching_residual/radial_norm_squared
                if (.not.ieee_is_finite(orbital_energy_correction)) then
                    solve_failed = .true.
                    return
                end if
                ! A large correction (notably for the first h/i orbitals) can make
                ! the old multiplicative upper bound negative. Keep the current
                ! trial inside the updated interval; the next iteration bisects it
                ! if the proposed correction falls outside the bounds.
                if (orbital_energy_correction < 0.0_real64) then
                    upper_binding_energy_bound = max(orbital_energy_parameters(orbital_index), &
                        upper_binding_energy_bound*(1.0_real64 - 0.2e00_real64* &
                        & abs(orbital_energy_correction/ &
                        & orbital_energy_parameters(orbital_index))))
                else
                    lower_binding_energy_bound = min(orbital_energy_parameters(orbital_index), &
                        lower_binding_energy_bound*(1.0_real64 + 0.2e00_real64* &
                        & abs(orbital_energy_correction/ &
                        & orbital_energy_parameters(orbital_index))))
                end if
                orbital_origin_parameters(orbital_index) = orbital_origin_parameters(orbital_index)/sqrt(radial_norm_squared)
                cycle
            end if
            exit
        end do
        ! Normalize the radial components and the leading coefficient at the origin.
        normalization_factor = 1.0_real64/sqrt(radial_norm_squared)
        orbital_origin_parameters(orbital_index) = orbital_origin_parameters(orbital_index)*normalization_factor
        radial_large_components(:radial_point_count,orbital_index) = radial_large_components(:radial_point_count, &
            & orbital_index)*normalization_factor
        radial_small_components(:radial_point_count,orbital_index) = radial_small_components(:radial_point_count, &
            & orbital_index)*normalization_factor
        ! Trim the tail where the large component falls below the matching tolerance.
        tail_grid_index = radial_point_count + 1
        do
            tail_grid_index = tail_grid_index - 1
            if (abs(radial_large_components(tail_grid_index,orbital_index)) < radial_matching_tolerance) then
                radial_large_components(tail_grid_index,orbital_index) = 0.0_real64
                radial_small_components(tail_grid_index,orbital_index) = 0.0_real64
            else
                orbital_last_grid_index(orbital_index) = tail_grid_index
                exit
            end if
        end do
        return
    end subroutine solve_homogeneous_radial_equation
end module solve_homogeneous_radial_equation_interface
