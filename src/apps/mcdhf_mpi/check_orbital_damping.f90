! Check the damping controls before applying orbital updates.
module check_orbital_damping_interface
    implicit none (type, external)

    ! Module interface
    private
    public :: check_orbital_damping
contains

    subroutine check_orbital_damping(unused_damping_flag, orbital_index, previous_relative_energy_change, orbital_energy_change)
        ! Module dependencies
        use, intrinsic :: iso_fortran_env, only: real64
        use scf_damping_factors, only: orbital_damping_factors
        use orbital_csf_basis, only: orbital_energy_parameters
        implicit none (type, external)

        ! Arguments
        integer, intent(inout) :: unused_damping_flag
        integer, intent(in) :: orbital_index
        real(real64), intent(inout) :: previous_relative_energy_change
        real(real64), intent(inout) :: orbital_energy_change

        ! Local declarations
        logical :: adaptive_damping_enabled
        ! A nonnegative damping factor enables adaptation to oscillation.
        adaptive_damping_enabled = orbital_damping_factors(orbital_index) >= 0.0_real64
        if (unused_damping_flag /= orbital_index) then
            if (adaptive_damping_enabled) orbital_damping_factors(orbital_index) = &
                & 0.75_real64*orbital_damping_factors(orbital_index)
        else
            orbital_energy_change = orbital_energy_change-orbital_energy_parameters(orbital_index)
            if (adaptive_damping_enabled) then
                if (previous_relative_energy_change*orbital_energy_change > 0.0_real64) then
                    orbital_damping_factors(orbital_index) = 0.75_real64*orbital_damping_factors(orbital_index)
                else
                    orbital_damping_factors(orbital_index) = 0.25_real64+0.75_real64*orbital_damping_factors(orbital_index)
                end if
            end if
        end if
        if (unused_damping_flag == orbital_index) then
            previous_relative_energy_change = orbital_energy_change
        else
            previous_relative_energy_change = orbital_energy_change-orbital_energy_parameters(orbital_index)
        end if
        unused_damping_flag = orbital_index
        return
    end subroutine check_orbital_damping
end module check_orbital_damping_interface
