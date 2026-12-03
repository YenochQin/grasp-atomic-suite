module read_transition_angular_coefficients_interface
    implicit none (type, external)

    ! Module interface
    private
    public :: read_transition_angular_coefficients
contains

    !   This routine loads  coefficients with parity and  rank specified
    !   by KP(JKP) into the arrays ISLDR and XSLDR.  IOPAR is the parity
    !   (+/- 1) and is determined from the sign of  KP(JKP).
    !
    ! Last revision: 28 Dec 1992
    ! Updated by Jacek Bieron. Last revision: 10 Mar 1994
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
