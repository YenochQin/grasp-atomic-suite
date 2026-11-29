module load_final_lsj_labels_interface
    implicit none (type, external)

    private
    public :: load_final_lsj_labels
contains

    ! Read the final state's LSJ labels.
    subroutine load_final_lsj_labels(name, from_ci)
        use transition_lsj_label_reader, only: read_lsj_labels
        use transition_lsj_labels, only: nvectotf, iopen_status2, lev_pos_2, lev_j_2, lev_par_2, &
            rlev_ener_2, string_csf2
        implicit none (type, external)

        character(*), intent(in) :: name
        logical, intent(in) :: from_ci

        call read_lsj_labels(name, from_ci, nvectotf, iopen_status2, lev_pos_2, lev_j_2, lev_par_2, &
            rlev_ener_2, string_csf2, "2", "load_final_lsj_labels")
    end subroutine load_final_lsj_labels
end module load_final_lsj_labels_interface
