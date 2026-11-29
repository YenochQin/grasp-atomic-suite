add_library(transition_serial STATIC
    calculate_biorthogonal_overlap.f90
    load_final_transition_basis.f90
    load_initial_transition_basis.f90
    merge_transition_basis_records.f90
    merge_transition_csf_bases.f90
    open_transition_angular_cache.f90
    read_multipole_options.f90
    read_transition_angular_coefficients.f90
    read_transition_options.f90
    write_transition_angular_coefficients.f90
    write_transition_csf_weights.f90
    write_transition_level_energies.f90
)
target_link_libraries_Fortran(transition_serial PUBLIC transition_common spin_angular breit_angular_support core grasp_shared)
install_transition_libraries(transition_serial transition_common)
retire_fortran_modules("transition_serial"
    read_final_radial_wavefunctions_interface read_initial_radial_wavefunctions_interface sort_transition_angular_coefficients_interface
)
