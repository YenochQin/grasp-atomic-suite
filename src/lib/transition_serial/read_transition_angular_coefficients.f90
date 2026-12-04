module read_transition_angular_coefficients_interface
    implicit none (type, external)

    ! Module interface
    private
    public :: read_transition_angular_coefficients
contains

    ! Read the next block pair from the serial angular stream at its current position.
    ! The legacy interface retains the operator parity, multipole index and state names.
    subroutine read_transition_angular_coefficients(operator_parity, transition_type_index, name, transition_angular_unit)
        use transition_angular_generation, only: read_angular_block
        ! Arguments
        integer, intent(in) :: transition_angular_unit
        integer  :: operator_parity
        integer, intent(in) :: transition_type_index
        character(*), intent(in) :: name(2)

        call read_angular_block(transition_angular_unit, distributed=.false.)
    end subroutine read_transition_angular_coefficients
end module read_transition_angular_coefficients_interface
