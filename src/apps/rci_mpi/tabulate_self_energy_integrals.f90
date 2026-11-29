module tabulate_self_energy_integrals_interface
    implicit none (type, external)

    private
    public :: tabulate_self_energy_integrals
contains

    subroutine tabulate_self_energy_integrals(slfint)
        use, intrinsic :: iso_fortran_env, only: real64
        use grasp_parameters, only: max_orbitals
        use self_energy_integral_tabulation, only: self_energy_principal_cutoff, tabulate_self_energy_integrals_for_cutoff
        use mpi_state, only: mpi_bcast, mpi_comm_world, mpi_error_code, mpi_integer, mpi_rank
        implicit none (type, external)

        real(real64), intent(out) :: slfint(max_orbitals)

        integer :: maximum_principal_n

        if (mpi_rank == 0) maximum_principal_n = self_energy_principal_cutoff()
        call mpi_bcast(maximum_principal_n, 1, mpi_integer, 0, mpi_comm_world, mpi_error_code)
        call tabulate_self_energy_integrals_for_cutoff(slfint, maximum_principal_n)
    end subroutine tabulate_self_energy_integrals
end module tabulate_self_energy_integrals_interface
