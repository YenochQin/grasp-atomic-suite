module bessel_function_workspace
    ! Module dependencies
    use, intrinsic :: iso_fortran_env, only: real64
    use grasp_parameters,   only:  max_radial_points
    implicit none (type, external)

    ! Module interface
    private :: real64

    ! Module state
    ! k = frequency scale * |E_a-E_b|/c in inverse bohr. The two slots hold orbital pairs.
    real(real64) :: breit_photon_wave_numbers(2)
    ! Dimensionless normalized Breit kernels Phi_K(kr)-1 and Psi_K(kr)-1, indexed by rank slot, pair slot and grid point.
    real(real64) :: breit_phi_minus_one(2, 2, max_radial_points), breit_psi_minus_one(2, 2, max_radial_points)
    real(real64) :: transition_spherical_bessel_values(max_radial_points, 3)
    real(real64) :: cross_component_product_difference(max_radial_points), same_component_product_sum(max_radial_points)
end module bessel_function_workspace
