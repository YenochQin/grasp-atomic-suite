! Infer an orbital's screening charge from its relativistic hydrogenic energy.
module electron_screening_factor_interface
    implicit none (type, external)

    ! Module interface
    private
    public :: electron_screening_factor
contains

    ! Infer the effective charge Z_eff from the relativistic hydrogenic orbital energy E(n,k).
    ! Let beta = alpha Z_eff and nu = n + sqrt(k^2 - beta^2) - abs(k).
    ! Then E(n,k) / Z_eff^2 = ((1 + beta^2 / nu^2)^(-1/2) - 1) / beta^2.
    ! Return -speed_of_light_au when the effective charge cannot be computed.
    real(real64) function electron_screening_factor (orbital_index)
        ! Module dependencies
        use, intrinsic :: iso_fortran_env, only: real32
        use, intrinsic :: iso_fortran_env, only: real64
        use atomic_calculation_state, only: nuclear_charge, speed_of_light_au
        use orbital_csf_basis, only: orbital_energy_parameters, orbital_kappa, orbital_principal_n
        implicit none (type, external)

        ! Arguments
        integer , intent(in) :: orbital_index

        ! Local declarations
        real(real64) :: energy_factor, quadratic_coefficient, half_linear_term_magnitude, constant_term, &
            & quarter_discriminant, scaled_effective_charge
        ! The stored orbital energy parameter is -E(n,k).
        energy_factor = 1 - orbital_energy_parameters(orbital_index)/(speed_of_light_au*speed_of_light_au)
        energy_factor = 1/(energy_factor*energy_factor) - 1
        if (energy_factor < 0.0_real32) then
            electron_screening_factor = -speed_of_light_au
            return
        end if
        energy_factor = 1/sqrt(energy_factor)
        quadratic_coefficient = 1 + energy_factor*energy_factor
        half_linear_term_magnitude = energy_factor*dble(orbital_principal_n(orbital_index)-iabs(orbital_kappa(orbital_index)))
        constant_term = &
            & dble((orbital_principal_n(orbital_index)-iabs(orbital_kappa(orbital_index)))**2-orbital_kappa(orbital_index)**2)
        quarter_discriminant = half_linear_term_magnitude*half_linear_term_magnitude - quadratic_coefficient*constant_term
        if (quarter_discriminant < 0.0_real32) then
            electron_screening_factor = -speed_of_light_au
            return
        end if
        scaled_effective_charge = half_linear_term_magnitude + sqrt(quarter_discriminant)
        scaled_effective_charge = scaled_effective_charge/quadratic_coefficient
        electron_screening_factor = nuclear_charge - scaled_effective_charge*speed_of_light_au
        return
    end function electron_screening_factor
end module electron_screening_factor_interface
