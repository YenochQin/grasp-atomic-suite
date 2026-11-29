! Form overlaps between the initial and final orbital sets for the biorthogonal transformation.
module calculate_biorthogonal_overlap_interface
    implicit none (type, external)

    ! Module interface
    private
    public :: calculate_biorthogonal_overlap
contains

    !   This subroutine calculates the initial and final state
    !   radial overlap matrix
    !
    ! Written by Per Jonsson
    subroutine calculate_biorthogonal_overlap
        ! Module dependencies
        use, intrinsic :: iso_fortran_env, only: real64
        use biorthogonal_orbital_sets, only: final_orbital_symmetry_labels, initial_orbital_symmetry_labels, &
            final_orbital_count, initial_orbital_count, final_orbital_principal_n, final_orbital_kappa, &
            initial_orbital_principal_n, initial_orbital_kappa
        use weighted_radial_overlap, only: calculate_biorthogonal_radial_overlap
        implicit none (type, external)

        ! Local declarations
        integer :: i, j
        real(real64) :: result

        do i = 1, initial_orbital_count
            do j = 1, final_orbital_count
                if (initial_orbital_kappa(i) /= final_orbital_kappa(j)) cycle
                call calculate_biorthogonal_radial_overlap(i, j, result)

                write (*,'(a,i2,a,a,i2,a,a,e20.13)') "<",initial_orbital_principal_n(i),initial_orbital_symmetry_labels(i), &
                    "|",final_orbital_principal_n(j),final_orbital_symmetry_labels(j),"> =", &
                    result
            end do
        end do

        return
    end subroutine calculate_biorthogonal_overlap
end module calculate_biorthogonal_overlap_interface
