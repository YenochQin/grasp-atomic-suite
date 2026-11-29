add_executable(rtransition
    write_transition_probability.f90
    calculate_oscillator_strengths.f90
    rtransition_main.f90
)
target_link_libraries_Fortran(rtransition PUBLIC transition_serial transition_common davidson_eigensolver spin_angular breit_angular_support core grasp_shared)
install(TARGETS rtransition DESTINATION bin/)
