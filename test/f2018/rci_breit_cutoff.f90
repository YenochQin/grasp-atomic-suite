program check_rci_breit_cutoff
    use, intrinsic :: iso_fortran_env, only: real64
    use angular_coefficient_buffer, only: manage_angular_coefficient_buffer
    use angular_coefficient_buffer_state, only: angular_coefficient_count, angular_coefficient_labels, angular_coefficients
    use breit_angular_coefficient_buffer, only: collect_breit_angular_coefficient
    use debug_output_settings, only: angular_coefficient_debug_flag
    use numeric_constants, only: angular_tolerance
    implicit none (type, external)

    real(real64) :: below, above

    angular_coefficient_debug_flag = 0
    call manage_angular_coefficient_buffer(1)
    angular_coefficient_count = 0
    below = nearest(angular_tolerance, -1.0_real64)
    above = nearest(angular_tolerance, 1.0_real64)

    call collect_breit_angular_coefficient(1, 2, 3, 4, 5, 6, 7, 8, below)
    call collect_breit_angular_coefficient(1, 2, 3, 4, 5, 6, 7, 8, -angular_tolerance)
    call collect_breit_angular_coefficient(1, 2, 3, 4, 5, 6, 7, 8, angular_tolerance)
    if (angular_coefficient_count /= 0) error stop "RCI retained a coefficient at or below the cutoff"

    call collect_breit_angular_coefficient(1, 2, 3, 4, 5, 6, 7, 8, above)
    call collect_breit_angular_coefficient(1, 2, 3, 4, 5, 6, 7, 8, -above)
    if (angular_coefficient_count /= 2) error stop "RCI discarded a coefficient above the cutoff"
    if (any(angular_coefficients(:2) /= [above, -above])) error stop "RCI changed a retained coefficient"
    if (any(angular_coefficient_labels(:,1) /= [4, 5, 6, 7, 3, 8])) error stop "RCI changed the integral label"
    call manage_angular_coefficient_buffer(3)
end program check_rci_breit_cutoff
