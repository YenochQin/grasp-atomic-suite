module write_transition_csf_weights_interface
    implicit none (type, external)
    private
    public :: write_transition_csf_weights
contains
    ! Return the signed contraction for one initial/final level pair through the serial interface.
    subroutine write_transition_csf_weights(coulomb_or_magnetic_amplitude, babushkin_amplitude, &
        initial_level_index, final_level_index)
        use, intrinsic :: iso_fortran_env, only: real64
        use transition_csf_contraction, only: contract_transition_amplitudes
        real(real64), intent(out) :: coulomb_or_magnetic_amplitude, babushkin_amplitude
        integer, intent(in) :: initial_level_index, final_level_index
        call contract_transition_amplitudes(coulomb_or_magnetic_amplitude, babushkin_amplitude, &
            initial_level_index, final_level_index)
    end subroutine write_transition_csf_weights
end module write_transition_csf_weights_interface
