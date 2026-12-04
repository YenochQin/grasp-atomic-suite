! Project an updated orbital against earlier-index or fixed orbitals of the same kappa.
module orthogonalize_to_more_consistent_orbitals_interface
    implicit none (type, external)

    ! Module interface
    private
    public :: orthogonalize_to_more_consistent_orbitals
contains

    ! Normalize and trim the projected spinor if at least one reference orbital was used.
    subroutine orthogonalize_to_more_consistent_orbitals(orbital_index, orbital_sign_reversal_count)
        !  Module dependencies
        use, intrinsic :: iso_fortran_env, only: real64
        use grasp_parameters,    only: max_radial_points
        use atomic_calculation_state, only: working_tolerance, max_radial_points
        use orbital_csf_basis, only: orbital_count, orbital_kappa
        use scf_orbital_order, only: orbital_update_order
        use orbital_inversion_flags, only: suppress_radial_inversion
        use fixed_orbital_flags, only: is_orbital_fixed
        use radial_wavefunctions, only: orbital_last_grid_index, orbital_origin_parameters, radial_large_components, &
            radial_small_components
        use weighted_radial_overlap, only: integrate_weighted_radial_overlap
        use radial_node_count, only: count_radial_nodes
        implicit none (type, external)

        ! Arguments
        integer, intent(in) :: orbital_index
        integer , intent(inout) :: orbital_sign_reversal_count

        ! Local declarations
        integer :: reference_order_position, reference_orbital_index, overlap_last_grid_index, nncff
        real(real64) :: eps, projection_overlap, original_norm_squared, signed_normalization, sgn
        logical :: check, changed
        eps = working_tolerance*0.01_real64
        check = .not.suppress_radial_inversion(orbital_index)
        changed = .false.
        do reference_order_position = 1, orbital_count
            reference_orbital_index = orbital_update_order(reference_order_position)
            ! Use orbital indices here. The traversal itself follows orbital_update_order.
            if (.not.(orbital_kappa(reference_orbital_index)==orbital_kappa(orbital_index) .and. &
                (reference_orbital_index<orbital_index .or. is_orbital_fixed(reference_orbital_index)))) cycle

            changed = .true.
            ! Compute overlap
            projection_overlap = integrate_weighted_radial_overlap(orbital_index,reference_orbital_index,0)
            ! Schmidt orthogonalise
            orbital_origin_parameters(orbital_index) = orbital_origin_parameters(orbital_index) - &
                & projection_overlap*orbital_origin_parameters(reference_orbital_index)
            overlap_last_grid_index = max(orbital_last_grid_index(orbital_index),orbital_last_grid_index(reference_orbital_index))
            radial_large_components(:overlap_last_grid_index,orbital_index) = radial_large_components(:overlap_last_grid_index, &
                & orbital_index) - projection_overlap*radial_large_components(:overlap_last_grid_index,reference_orbital_index)
            radial_small_components(:overlap_last_grid_index,orbital_index) = radial_small_components(:overlap_last_grid_index, &
                & orbital_index) - projection_overlap*radial_small_components(:overlap_last_grid_index,reference_orbital_index)
        end do
        if (changed) then
            ! Normalise
            orbital_last_grid_index(orbital_index) = overlap_last_grid_index
            original_norm_squared = integrate_weighted_radial_overlap(orbital_index,orbital_index,0)
            signed_normalization = 1.0_real64/sqrt(original_norm_squared)
            ! Determine if inversion is necessary
            if (check) then
                call count_radial_nodes (radial_large_components(:max_radial_points,orbital_index), overlap_last_grid_index, &
                    nncff, sgn)
                if (sgn < 0.0_real64) then
                    orbital_sign_reversal_count = orbital_sign_reversal_count + 1
                    signed_normalization = -signed_normalization
                end if
            end if
            ! Perform normalization and/or inversion
            orbital_origin_parameters(orbital_index) = signed_normalization*orbital_origin_parameters(orbital_index)
            radial_large_components(2:overlap_last_grid_index,orbital_index) = signed_normalization*radial_large_components &
                (2:overlap_last_grid_index,orbital_index)
            radial_small_components(2:overlap_last_grid_index,orbital_index) = signed_normalization*radial_small_components &
                (2:overlap_last_grid_index,orbital_index)
            ! Trim both components using the large-component threshold.
            overlap_last_grid_index = overlap_last_grid_index + 1
            do
                overlap_last_grid_index = overlap_last_grid_index - 1
                if (abs(radial_large_components(overlap_last_grid_index,orbital_index)) < eps) then
                    radial_large_components(overlap_last_grid_index,orbital_index) = 0.0_real64
                    radial_small_components(overlap_last_grid_index,orbital_index) = 0.0_real64
                else
                    orbital_last_grid_index(orbital_index) = overlap_last_grid_index
                    exit
                end if
            end do
        end if
        return
    end subroutine orthogonalize_to_more_consistent_orbitals
end module orthogonalize_to_more_consistent_orbitals_interface
