module right_csf_subshell_occupation_interface
    implicit none (type, external)

    ! Module interface
    private
    public :: right_csf_subshell_occupation
contains

    ! Return the occupation at the given subshell and CSF indices in the active basis.
    integer function right_csf_subshell_occupation (subshell_index, csf_index)
        ! Module dependencies
        use csf_quantum_queries, only: csf_occupation
        implicit none (type, external)

        ! Arguments
        integer, intent(in) :: subshell_index
        integer, intent(in) :: csf_index

        right_csf_subshell_occupation = csf_occupation(subshell_index,csf_index)
        return
    end function right_csf_subshell_occupation
end module right_csf_subshell_occupation_interface
