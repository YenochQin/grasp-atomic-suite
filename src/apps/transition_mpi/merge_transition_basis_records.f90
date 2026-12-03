! Merge the two loaded CSF bases and report any incompatibility with both state names.
module merge_transition_basis_records_interface
    implicit none (type, external)

    ! Module interface
    private
    public :: merge_transition_basis_records
contains

    subroutine merge_transition_basis_records(state_path_prefixes,initial_core_subshell_count,final_core_subshell_count)
        ! Module dependencies
        use csf_basis_merging, only: merge_csf_bases
        use mpi_csf_collectives, only: require_collective_success
        implicit none (type, external)

        ! Arguments
        character(*), intent(in) :: state_path_prefixes(2)
        integer, intent(in) :: initial_core_subshell_count,final_core_subshell_count

        ! Local declarations
        integer :: merge_status
        character(len=256) :: merge_message
        call merge_csf_bases(initial_core_subshell_count,final_core_subshell_count,merge_status,merge_message)
        if (merge_status /= 0) write(*,*) "CSF descriptor merge ",trim(state_path_prefixes(1))," / ", &
            & trim(state_path_prefixes(2)),": ",trim(merge_message)
        call require_collective_success(merge_status)
    end subroutine merge_transition_basis_records
end module merge_transition_basis_records_interface
