module write_transition_angular_coefficients_interface
    implicit none (type, external)
    private
    public :: write_transition_angular_coefficients
contains
    ! Prepare one multipole's angular stream in serial block-pair order.
    subroutine write_transition_angular_coefficients(operator_parity, transition_type_index, name, transition_angular_unit)
        use transition_angular_generation, only: prepare_angular_coefficients
        integer, intent(out) :: operator_parity, transition_angular_unit
        integer, intent(in) :: transition_type_index
        character(*), intent(in) :: name(2)
        call prepare_angular_coefficients(operator_parity, transition_type_index, name, transition_angular_unit)
    end subroutine write_transition_angular_coefficients
end module write_transition_angular_coefficients_interface
