module self_energy_integral_tabulation
    implicit none (type, external)

    private
    public :: self_energy_principal_cutoff, tabulate_self_energy_integrals_for_cutoff
contains

    integer function self_energy_principal_cutoff() result(maximum_principal_n)
        use qed_orbital_cutoffs, only: self_energy_cutoff_flag, self_energy_max_principal_n
        implicit none (type, external)

        maximum_principal_n = 8
        if (self_energy_cutoff_flag == 1) maximum_principal_n = self_energy_max_principal_n
    end function self_energy_principal_cutoff

    ! Estimate F(Z alpha) for each orbital included by the cutoff.
    ! Modified from subroutine QED by Yu Zou, last update 13 Mar 2000.
    subroutine tabulate_self_energy_integrals_for_cutoff(slfint, maximum_principal_n)
        use, intrinsic :: iso_fortran_env, only: real64
        use grasp_parameters, only: max_orbitals, max_radial_points
        use atomic_calculation_state, only: nuclear_charge, pi, speed_of_light_au
        use orbital_csf_basis, only: orbital_count, orbital_principal_n, orbital_kappa
        use radial_wavefunctions, only: orbital_last_grid_index, radial_large_components, radial_small_components
        use radial_density_ratio_interface, only: radial_density_ratio
        use hydrogenic_self_energy_factor_interface, only: hydrogenic_self_energy_factor
        implicit none (type, external)

        ! Arguments
        real(real64), intent(out) :: slfint(max_orbitals)
        integer, intent(in) :: maximum_principal_n

        ! Local declarations
        integer :: orbital_index, npj, kappa, last_radial_index, i
        real(real64) :: ptemp(max_radial_points), qtemp(max_radial_points)
        real(real64) :: zeff, ratio, valu

        do orbital_index = 1, orbital_count
            npj = orbital_principal_n(orbital_index)
            if (npj <= maximum_principal_n) then
                kappa = orbital_kappa(orbital_index)
                last_radial_index = orbital_last_grid_index(orbital_index)
                ptemp(1) = 0.0_real64
                qtemp(1) = 0.0_real64
                do i = 2, last_radial_index
                    ptemp(i) = radial_large_components(i,orbital_index)
                    qtemp(i) = radial_small_components(i,orbital_index)
                end do
                zeff = nuclear_charge
                ratio = radial_density_ratio(ptemp,qtemp,last_radial_index,npj,kappa,zeff)
                valu = ratio*hydrogenic_self_energy_factor(npj,kappa,zeff)/dble(npj**3)
                slfint(orbital_index) = valu*zeff**4/(pi*speed_of_light_au**3)
            else
                slfint(orbital_index) = 0.0_real64
            end if
        end do
    end subroutine tabulate_self_energy_integrals_for_cutoff
end module self_energy_integral_tabulation
