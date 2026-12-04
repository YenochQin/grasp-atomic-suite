module csf_match_workspace
    implicit none (type, external)

    ! Module state
    integer :: unmatched_reference_csf_count, current_csf_matches_reference_flag
    integer, pointer :: reference_csf_match_flags(:)
    character(len=256), pointer :: csf_occupation_records(:), csf_subshell_quantum_records(:), csf_coupling_records(:)
    integer :: reference_csf_counts_by_block(20)
end module csf_match_workspace
