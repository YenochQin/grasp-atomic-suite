! Write the diagonal and off-diagonal hyperfine results for the selected levels.
module write_hyperfine_energies_interface
    implicit none (type, external)

    ! Module interface
    private
    public :: write_hyperfine_energies
contains

    ! Always report level energies in Hartrees, Kaysers, and eV.
    ! Modes 1 and 3 also report adjacent spacings. Modes 2 and 3 report energies relative to the first level.
    subroutine write_hyperfine_energies(hamiltonian_energy_shift, shifted_eigenvalues, level_two_j_plus_one, level_parity_signs, &
                & level_indices, level_count, energy_separation_mode)
        ! Module dependencies
        use calculation_file_units, only: hyperfine_output_unit, summary_output_unit
        use, intrinsic :: iso_fortran_env, only: real64
        use atomic_calculation_state, only: hartree_to_wavenumber_cm, hartree_to_ev
        use angular_symmetry_labels, only: format_j_label, parity_labels
        implicit none (type, external)

        ! Arguments
        integer, intent(in) :: level_count
        integer, intent(in) :: energy_separation_mode
        real(real64), intent(in) :: hamiltonian_energy_shift
        integer, intent(in) :: level_two_j_plus_one(level_count)
        integer, intent(in) :: level_parity_signs(level_count)
        integer, intent(in) :: level_indices(level_count)
        real(real64), intent(in) :: shifted_eigenvalues(level_count)

        ! Local declarations
        integer      :: level_index, reported_root_index, parity_label_index
        real(real64) :: reported_energy_hartree, reported_wavenumber_cm, reported_energy_ev
        ! Always print the eigenenergies
        write (summary_output_unit, '(/,"Eigenenergies:")')
        write (summary_output_unit, '(/,"Level  J Parity",7x,"Hartrees",14x,"Kaysers",16x,"eV"/)')
        write (hyperfine_output_unit, '(/,"Eigenenergies:")')
        write (hyperfine_output_unit, '(/,"Level  J Parity",7x,"Hartrees",14x,"Kaysers",16x,"eV"/)')
        do level_index = 1, level_count
            reported_root_index = level_indices(level_index)
            reported_energy_hartree = shifted_eigenvalues(level_index) + hamiltonian_energy_shift
            reported_wavenumber_cm = reported_energy_hartree*hartree_to_wavenumber_cm
            reported_energy_ev = reported_energy_hartree*hartree_to_ev
            parity_label_index = (level_parity_signs(level_index)+3)/2
            write (summary_output_unit, '(1i3,2x,2a,1p,3d22.14)') reported_root_index, &
                & format_j_label(level_two_j_plus_one(level_index)), parity_labels(parity_label_index), reported_energy_hartree, &
                & reported_wavenumber_cm, reported_energy_ev
            write (hyperfine_output_unit, '(1i3,2x,2a,1p,3d22.14)') reported_root_index, &
                & format_j_label(level_two_j_plus_one(level_index)), parity_labels(parity_label_index), reported_energy_hartree, &
                & reported_wavenumber_cm, reported_energy_ev
        end do
        if (level_count > 1) then
            ! Energy separations
            if (energy_separation_mode==1 .or. energy_separation_mode==3) then
                write (summary_output_unit, '(/,"Energy of each level relative to immediately lower"," level:")')
                write (summary_output_unit, '(/,"Level  J Parity",7x,"Hartrees",14x,"Kaysers",16x,"eV"/)')
                write (hyperfine_output_unit, '(/,"Energy of each level relative to immediately lower"," level:")')
                write (hyperfine_output_unit, '(/,"Level  J Parity",7x,"Hartrees",14x,"Kaysers",16x,"eV"/)')
                do level_index = 2, level_count
                    reported_root_index = level_indices(level_index)
                    reported_energy_hartree = shifted_eigenvalues(level_index) - shifted_eigenvalues(level_index-1)
                    reported_wavenumber_cm = reported_energy_hartree*hartree_to_wavenumber_cm
                    reported_energy_ev = reported_energy_hartree*hartree_to_ev
                    parity_label_index = (level_parity_signs(level_index)+3)/2
                    write (summary_output_unit, '(1i3,2x,2a,1p,3d22.14)') reported_root_index, &
                & format_j_label(level_two_j_plus_one(level_index)), &
                        & parity_labels(parity_label_index), &
                        & reported_energy_hartree, reported_wavenumber_cm, reported_energy_ev
                    write (hyperfine_output_unit, '(1i3,2x,2a,1p,3d22.14)') reported_root_index, &
                & format_j_label(level_two_j_plus_one(level_index)), &
                        & parity_labels(parity_label_index), reported_energy_hartree, reported_wavenumber_cm, reported_energy_ev
                end do
            end if
            ! Energies relative to level 1
            if (energy_separation_mode==2 .or. energy_separation_mode==3) then
                write (summary_output_unit, '(/,"Energy of each level relative to lowest level:")')
                write (summary_output_unit, '(/,"Level  J Parity",7x,"Hartrees",14x,"Kaysers",16x,"eV"/)')
                write (hyperfine_output_unit, '(/,"Energy of each level relative to lowest level:")')
                write (hyperfine_output_unit, '(/,"Level  J Parity",7x,"Hartrees",14x,"Kaysers",16x,"eV"/)')
                do level_index = 2, level_count
                    reported_root_index = level_indices(level_index)
                    reported_energy_hartree = shifted_eigenvalues(level_index) - shifted_eigenvalues(1)
                    reported_wavenumber_cm = reported_energy_hartree*hartree_to_wavenumber_cm
                    reported_energy_ev = reported_energy_hartree*hartree_to_ev
                    parity_label_index = (level_parity_signs(level_index)+3)/2
                    write (summary_output_unit, '(1i3,2x,2a,1p,3d22.14)') reported_root_index, &
                & format_j_label(level_two_j_plus_one(level_index)), &
                        & parity_labels(parity_label_index), &
                        & reported_energy_hartree, reported_wavenumber_cm, reported_energy_ev
                    write (hyperfine_output_unit, '(1i3,2x,2a,1p,3d22.14)') reported_root_index, &
                & format_j_label(level_two_j_plus_one(level_index)), &
                        & parity_labels(parity_label_index), reported_energy_hartree, reported_wavenumber_cm, reported_energy_ev
                end do
            end if
        end if
        return
    end subroutine write_hyperfine_energies
end module write_hyperfine_energies_interface
