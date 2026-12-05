set(RADIAL_DENSITY_SOURCES
    read_mixing_blocks.f90
    read_radial_density_input.f90
    configure_debug_output.f90
    natural_orbitals.f90 density_calculation.f90 radial_density_main.f90
)

if(GRASP_BUILD_SERIAL_APPS)
    add_executable(radial-density density_parallel_serial.f90 ${RADIAL_DENSITY_SOURCES})
    setup_fortran_modules(radial-density)
    target_link_libraries_Fortran(radial-density PUBLIC spin_angular core grasp_shared)
    install(TARGETS radial-density DESTINATION bin/)
endif()

if(TARGET mpi_module)
    add_executable(radial-density_mpi density_parallel_mpi.f90 ${RADIAL_DENSITY_SOURCES})
    setup_fortran_modules(radial-density_mpi)
    target_link_libraries_Fortran(radial-density_mpi PUBLIC mpi_module spin_angular core grasp_shared)
    install(TARGETS radial-density_mpi DESTINATION bin/)
endif()
