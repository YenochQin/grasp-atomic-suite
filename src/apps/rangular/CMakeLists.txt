add_executable(spin-angular
    rangular_reuse.f90
    rangular_input.f90
    try_allocate_sort_buffers.f90
    read_calculation_options.f90
    sort_mcp_coefficients.f90
    sort_mcp_coefficients_in_memory.f90
    write_mcp_sparsity_summary.f90
    write_mcp_sparsity.f90
    compute_mcp_angular_coefficients.f90
    configure_debug_output.f90
    connect_mcp_files.f90
    open_mcp_outputs.f90
    open_temporary_mcp_channels.f90
    rangular_main.f90
)
target_link_libraries_Fortran(spin-angular PUBLIC rangular_support spin_angular breit_angular_support core grasp_shared)
install(TARGETS spin-angular DESTINATION bin/)
setup_fortran_modules(spin-angular)
