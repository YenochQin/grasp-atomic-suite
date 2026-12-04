module davidson_convergence
    implicit none (type, external)

    ! Module interface
    private
    public :: check_davidson_convergence
contains
    ! Screen selected Ritz pairs using value changes and recent basis coefficients.
    ! With room to expand, the iteration checks full-space residuals before accepting the selected roots.
    logical function check_davidson_convergence (subspace_size, spectrum_end_pair_count, selected_pair_count, &
        selected_pair_indices, &
        ritz_coefficients, ritz_values, convergence_flags, eigenvalue_tolerance, coefficient_tolerance, &
        recent_coefficient_maxima, unsorted_pair_indices, previous_ritz_values, recent_columns_or_pending_pairs, &
        pending_pair_indices) result (screening_passed)
        ! Module dependencies
        use, intrinsic :: iso_fortran_env, only: real64
        use blas_lapack_interfaces, only: idamax
        implicit none (type, external)

        ! Arguments
        integer , intent(in) :: subspace_size
        integer , intent(in) :: spectrum_end_pair_count
        integer , intent(in) :: selected_pair_count
        integer , intent(inout) :: recent_columns_or_pending_pairs
        real(real64) , intent(in) :: eigenvalue_tolerance
        real(real64) , intent(in) :: coefficient_tolerance
        integer , intent(in) :: selected_pair_indices(selected_pair_count)
        integer, intent(inout) :: convergence_flags(spectrum_end_pair_count)
        integer , intent(inout) :: unsorted_pair_indices(selected_pair_count)
        integer , intent(out) :: pending_pair_indices(selected_pair_count)
        real(real64) , intent(in) :: ritz_coefficients(subspace_size*spectrum_end_pair_count)
        real(real64) , intent(in) :: ritz_values(spectrum_end_pair_count)
        real(real64), intent(inout) :: recent_coefficient_maxima(selected_pair_count)
        real(real64) , intent(in) :: previous_ritz_values(spectrum_end_pair_count)

        ! Local declarations
        integer :: unconverged_value_count, target_position, selected_ritz_index, pending_screen_pair_count, &
            last_coefficient_index, &
            coefficient_offset, relative_maximum_index, saved_pair_index
        integer :: pending_position
        real(real64) :: max_recent_coefficient, saved_coefficient_maximum
        logical :: coefficients_converged
        coefficients_converged = .false.
        unconverged_value_count = 0
        do target_position = 1, selected_pair_count
            selected_ritz_index = selected_pair_indices(target_position)
            if (abs(previous_ritz_values(selected_ritz_index)-ritz_values(selected_ritz_index)) < eigenvalue_tolerance) cycle
            unconverged_value_count = unconverged_value_count + 1
        end do
        if (unconverged_value_count == 0) then
            screening_passed = .true.
            return
        end if
        ! Test the newest coefficients, using at least the last one. A flag of 1 here
        ! means the coefficient screen passed. The caller still checks that root's residual.
        pending_screen_pair_count = 0
        do target_position = 1, selected_pair_count
            last_coefficient_index = subspace_size*selected_pair_indices(target_position)
            max_recent_coefficient = abs(ritz_coefficients(last_coefficient_index))
            do coefficient_offset = 1, recent_columns_or_pending_pairs - 1
                max_recent_coefficient = max(max_recent_coefficient, &
                    abs(ritz_coefficients(last_coefficient_index-coefficient_offset)))
            end do
            if (max_recent_coefficient < coefficient_tolerance) then
                convergence_flags(selected_pair_indices(target_position)) = 1
            else
                convergence_flags(selected_pair_indices(target_position)) = 0
                pending_screen_pair_count = pending_screen_pair_count + 1
                unsorted_pair_indices(pending_screen_pair_count) = selected_pair_indices(target_position)
                recent_coefficient_maxima(pending_screen_pair_count) = max_recent_coefficient
            end if
        end do

        recent_columns_or_pending_pairs = pending_screen_pair_count
        if (recent_columns_or_pending_pairs == 0) then
            coefficients_converged = .true.
        end if
        ! Prioritize the remaining pairs by descending recent coefficient magnitude.
        do pending_position = 1, recent_columns_or_pending_pairs
            relative_maximum_index = idamax(recent_columns_or_pending_pairs - pending_position + 1, &
                recent_coefficient_maxima(pending_position),1)
            pending_pair_indices(pending_position) = unsorted_pair_indices(relative_maximum_index+pending_position-1)

            saved_coefficient_maximum = recent_coefficient_maxima(relative_maximum_index+pending_position-1)
            recent_coefficient_maxima(relative_maximum_index+pending_position-1) &
                = recent_coefficient_maxima(pending_position)
            recent_coefficient_maxima(pending_position) = saved_coefficient_maximum
            saved_pair_index = unsorted_pair_indices(relative_maximum_index+pending_position-1)
            unsorted_pair_indices(relative_maximum_index+pending_position-1) = unsorted_pair_indices(pending_position)
            unsorted_pair_indices(pending_position) = saved_pair_index
        end do

        screening_passed = coefficients_converged
        return
    end function check_davidson_convergence
end module davidson_convergence
