add_executable(rtransition_mpi
    open_transition_angular_cache.f90
    calculate_biorthogonal_overlap.f90
    write_transition_csf_weights.f90
    write_transition_level_energies.f90
    read_multipole_options.f90
    read_transition_options.f90
    load_initial_transition_basis.f90
    load_final_transition_basis.f90
    read_transition_angular_coefficients.f90
    write_transition_angular_coefficients.f90
    merge_transition_basis_records.f90
    merge_transition_csf_bases.f90
    write_transition_probability.f90
    calculate_oscillator_strengths.f90
    rtransition_mpi_main.f90
)
target_link_libraries_Fortran(rtransition_mpi PUBLIC transition_common davidson_eigensolver spin_angular breit_angular_support grasp_mpi core grasp_shared)
install(TARGETS rtransition_mpi DESTINATION bin/)
