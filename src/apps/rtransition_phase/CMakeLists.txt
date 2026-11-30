add_executable(rtransition_phase
    write_transition_probability.f90
    calculate_oscillator_strengths.f90
    write_input_summary.f90
    rtransition_phase_main.f90
)
target_link_libraries_Fortran(rtransition_phase PUBLIC transition_serial transition_common davidson_eigensolver spin_angular breit_angular_support core grasp_shared)
install(TARGETS rtransition_phase DESTINATION bin/)
