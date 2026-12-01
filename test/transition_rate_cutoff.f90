program transition_rate_cutoff
    use, intrinsic :: iso_fortran_env, only: real64
    use atomic_calculation_state, only: einstein_a_au_to_si
    use transition_output_cutoff, only: passes_rate_cutoff, transition_probability_cutoff
    implicit none (type, external)

    ! An exact conversion factor puts both orientations exactly on the boundary.
    einstein_a_au_to_si = 8.0_real64
    if (.not. passes_rate_cutoff(0.0_real64, 4, 2)) error stop "default inclusive zero cutoff"
    transition_probability_cutoff = 8.0_real64
    if (.not. passes_rate_cutoff(-1.0_real64, 4, 2)) error stop "final level upper, at cutoff"
    if (.not. passes_rate_cutoff(0.5_real64, 2, 4)) error stop "initial level upper, at cutoff"
    if (passes_rate_cutoff(0.25_real64, 2, 4)) error stop "magnetic rate below cutoff"
    if (passes_rate_cutoff(-2.0_real64, 4, 2, -0.5_real64)) error stop "Babushkin rate below cutoff"
    if (passes_rate_cutoff(-0.5_real64, 4, 2, -2.0_real64)) error stop "Coulomb rate below cutoff"
    if (.not. passes_rate_cutoff(1.0_real64, 2, 4, 0.5_real64)) error stop "both electric rates pass"
end program transition_rate_cutoff
