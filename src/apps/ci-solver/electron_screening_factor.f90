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
    real(real64) function electron_screening_factor (j)
        ! Module dependencies
        use, intrinsic :: iso_fortran_env, only: real32
        use, intrinsic :: iso_fortran_env, only: real64
        use atomic_calculation_state, only: nuclear_charge, speed_of_light_au
        use orbital_csf_basis, only: orbital_energy_parameters, orbital_kappa, orbital_principal_n
        implicit none (type, external)

        ! Arguments
        integer , intent(in) :: j

        ! Local declarations
        real(real64) :: a, aa, bb, cc, t, beta
        ! The stored orbital energy parameter is -E(n,k).
        a = 1 - orbital_energy_parameters(j)/(speed_of_light_au*speed_of_light_au)
        a = 1/(a*a) - 1
        if (a < 0.0_real32) then
            electron_screening_factor = -speed_of_light_au
            return
        end if
        a = 1/sqrt(a)
        aa = 1 + a*a
        bb = a*dble(orbital_principal_n(j)-iabs(orbital_kappa(j)))
        cc = dble((orbital_principal_n(j)-iabs(orbital_kappa(j)))**2-orbital_kappa(j)**2)
        t = bb*bb - aa*cc
        if (t < 0.0_real32) then
            electron_screening_factor = -speed_of_light_au
            return
        end if
        beta = bb + sqrt(t)
        beta = beta/aa
        electron_screening_factor = nuclear_charge - beta*speed_of_light_au
        return
    end function electron_screening_factor
end module electron_screening_factor_interface
