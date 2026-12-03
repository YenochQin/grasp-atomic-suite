add_library(rangular_support STATIC
    angular_coefficient_channels.f90
    lbl_angular_reuse.f90
    locate_mcp_restart_position.f90
    mcp_generation_options.f90
    rangular_input_summary.f90
    rangular_profile.f90
    rangular_summary_file.f90
)
setup_fortran_modules(rangular_support)
target_link_libraries_Fortran(rangular_support PRIVATE core grasp_shared)
install(TARGETS rangular_support DESTINATION lib/)
