! Form the radial overlap matrix used to check orbital orthogonality.
module calculate_orbital_overlap_matrix_interface
    implicit none (type, external)

    ! Module interface
    private
    public :: calculate_orbital_overlap_matrix
contains

    !   This subroutine calculates the initial and final state
    !   radial overlap matrix
    !
    ! Written by Per Jonsson
    subroutine calculate_orbital_overlap_matrix
        ! Module dependencies
        use, intrinsic :: iso_fortran_env, only: real64
        use radial_quadrature_workspace, only: radial_workspace_a
        use biorthogonal_orbital_sets, only: final_orbital_symmetry_labels, initial_orbital_symmetry_labels, &
            final_orbital_count, initial_orbital_count, final_orbital_principal_n, final_orbital_kappa, &
            initial_orbital_principal_n, initial_orbital_kappa
        use mpi_state, only: mpi_rank
        use weighted_radial_overlap, only: calculate_biorthogonal_radial_overlap
        implicit none (type, external)

        ! Local declarations
        integer :: i, j
        real(real64) :: result

        do i = 1, initial_orbital_count
            do j = 1, final_orbital_count
                if (initial_orbital_kappa(i) /= final_orbital_kappa(j)) cycle
                ! Clear the full workspace for the orbital orthogonality check.
                radial_workspace_a = 0.0_real64
                call calculate_biorthogonal_radial_overlap(i, j, result)
                if (mpi_rank == 0)                                          &
                    write (*,'(a,i2,a,a,i2,a,a,e20.13)') "<",initial_orbital_principal_n(i), &
                        initial_orbital_symmetry_labels(i),"|",final_orbital_principal_n(j),final_orbital_symmetry_labels(j),"> =",&
                    result
            end do
        end do

        return
    end subroutine calculate_orbital_overlap_matrix
end module calculate_orbital_overlap_matrix_interface
