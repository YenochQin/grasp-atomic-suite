module right_csf_subshell_quantum_number_interface
    implicit none (type, external)

    ! Module interface
    private
    public :: right_csf_subshell_quantum_number
contains

    ! Read a paired left-basis subshell code. Slots 1, 2 and 3 are seniority, w and 2J+1.
    integer function right_csf_subshell_quantum_number (quantum_code_slot, subshell_index, csf_index)
        ! Module dependencies
        use csf_coupling_data,        only: left_subshell_quantum_codes
        implicit none (type, external)

        ! Arguments
        integer, intent(in) :: quantum_code_slot
        integer, intent(in) :: subshell_index
        integer, intent(in) :: csf_index

        right_csf_subshell_quantum_number = left_subshell_quantum_codes(subshell_index,quantum_code_slot,csf_index)
        return
    end function right_csf_subshell_quantum_number
end module right_csf_subshell_quantum_number_interface
