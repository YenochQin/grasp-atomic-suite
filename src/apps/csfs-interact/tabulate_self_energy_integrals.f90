module tabulate_self_energy_integrals_interface
    implicit none (type, external)

    private
    public :: tabulate_self_energy_integrals
contains

    subroutine tabulate_self_energy_integrals(slfint)
        use, intrinsic :: iso_fortran_env, only: real64
        use grasp_parameters, only: max_orbitals
        use self_energy_integral_tabulation, only: self_energy_principal_cutoff, tabulate_self_energy_integrals_for_cutoff
        implicit none (type, external)

        real(real64), intent(out) :: slfint(max_orbitals)

        call tabulate_self_energy_integrals_for_cutoff(slfint, self_energy_principal_cutoff())
    end subroutine tabulate_self_energy_integrals
end module tabulate_self_energy_integrals_interface
