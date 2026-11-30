module load_initial_lsj_labels_interface
    implicit none (type, external)

    private
    public :: load_initial_lsj_labels
contains

    ! Read the initial state's LSJ labels.
    subroutine load_initial_lsj_labels(name, from_ci)
        use transition_lsj_label_reader, only: read_lsj_labels
        use transition_lsj_labels, only: nvectoti, iopen_status1, lev_pos_1, lev_j_1, lev_par_1, &
            rlev_ener_1, string_csf1
        implicit none (type, external)

        character(*), intent(in) :: name
        logical, intent(in) :: from_ci

        call read_lsj_labels(name, from_ci, nvectoti, iopen_status1, lev_pos_1, lev_j_1, lev_par_1, &
            rlev_ener_1, string_csf1, "1", "load_initial_lsj_labels")
    end subroutine load_initial_lsj_labels
end module load_initial_lsj_labels_interface
