! Evaluate the Coulomb-type radial integral used by the transverse Breit kernel.
module coulomb_radial_integral_interface
    implicit none (type, external)

    ! Module interface
    private
    public :: coulomb_radial_integral
contains

    ! iw=0 uses the static kernel. Values 1 and 2 select the Bessel kernels for the (a,c) and (b,d) pairs.
    real(real64) function coulomb_radial_integral (recoupling_coefficient, orbital_a, orbital_c, rbd, orbital_b, orbital_d, &
        & multipole_rank, kernel_frequency_slot)
        ! Module dependencies
        use debug_output_settings, only: angular_debug_unit, ensure_debug_output
        use, intrinsic :: iso_fortran_env, only: real64
        use grasp_parameters,   only: max_radial_points
        use bessel_function_workspace, only: breit_spherical_bessel_values, breit_spherical_neumann_values, max_radial_points
        use debug_output_settings, only: rmcdhf_debug_flags
        use radial_grid_state, only: radial_derivative_over_radius
        use orbital_csf_basis, only: orbital_principal_n, orbital_symmetry_labels
        use radial_quadrature_workspace,  only: integration_last_index, radial_workspace_a, radial_workspace_b
        use radial_wavefunctions, only: current_radial_orbitals

        ! Procedure interfaces
        use evaluate_breit_hartree_z_interface, only: evaluate_breit_hartree_z

        ! Module dependencies
        use radial_quadrature, only: integrate_radial_grid
        implicit none (type, external)

        ! Arguments
        integer, intent(in) :: orbital_a, orbital_c
        integer, intent(in) :: orbital_b, orbital_d
        integer, intent(in) :: multipole_rank
        integer, intent(in) :: kernel_frequency_slot
        real(real64), intent(in) :: recoupling_coefficient(max_radial_points)
        real(real64), intent(in) :: rbd(max_radial_points)

        ! Local declarations
        integer :: mxrbd, mxrac
        real(real64) :: radial_integral_value

        mxrbd = min (current_radial_orbitals%last_grid_index(orbital_b),current_radial_orbitals%last_grid_index(orbital_d))
        mxrac = min (current_radial_orbitals%last_grid_index(orbital_a),current_radial_orbitals%last_grid_index(orbital_c))
        if (kernel_frequency_slot == 0) then
            radial_workspace_a(:mxrac) = recoupling_coefficient(:mxrac)
            integration_last_index = mxrac
            call evaluate_breit_hartree_z (multipole_rank, orbital_a, orbital_c)
            integration_last_index = min(integration_last_index,mxrbd)
            radial_workspace_a(1) = 0.0_real64
            radial_workspace_a(2:integration_last_index) = &
                rbd(2:integration_last_index)*radial_workspace_b(2:integration_last_index)* &
                    radial_derivative_over_radius(2:integration_last_index)
        else
            radial_workspace_a(:mxrac) = recoupling_coefficient(:mxrac)*(1.0_real64 + breit_spherical_bessel_values(1, &
                kernel_frequency_slot,:mxrac))
            integration_last_index = mxrac
            call evaluate_breit_hartree_z (multipole_rank, orbital_a, orbital_c)
            integration_last_index = min(integration_last_index,mxrbd)
            radial_workspace_a(1) = 0.0_real64
            radial_workspace_a(2:integration_last_index) = rbd(2:integration_last_index)*(1.0_real64 + &
                breit_spherical_neumann_values(1,kernel_frequency_slot, &
                2:integration_last_index))*radial_workspace_b(2:integration_last_index)*radial_derivative_over_radius(2:&
                integration_last_index)
        end if
        call integrate_radial_grid (radial_integral_value)
        coulomb_radial_integral = radial_integral_value
        if (rmcdhf_debug_flags(11)) then
            call ensure_debug_output()
            write (angular_debug_unit, '("_ (",1i2,")"/,"R     (",1i2,1a2,",",1i2,1a2,"|",1i2,1a2,",",1i2,1a2,";",1i2,&
                &") = ",1p,d19.12)') multipole_rank, orbital_principal_n(orbital_a), orbital_symmetry_labels(orbital_a), &
                & orbital_principal_n(orbital_c), &
                & orbital_symmetry_labels(orbital_c), orbital_principal_n(orbital_b)&
                , orbital_symmetry_labels(orbital_b), orbital_principal_n(orbital_d), orbital_symmetry_labels(orbital_d), &
                    kernel_frequency_slot, radial_integral_value
        end if
        return
        return
    end function coulomb_radial_integral
end module coulomb_radial_integral_interface
