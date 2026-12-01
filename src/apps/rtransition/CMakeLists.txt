add_executable(transition
    rtransition_main.f90
)
target_link_libraries_Fortran(transition PUBLIC transition_serial transition_common davidson_eigensolver spin_angular breit_angular_support core grasp_shared)
install(TARGETS transition DESTINATION bin/)
