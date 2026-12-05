add_executable(energy-levels energy_levels_main.f90)
target_link_libraries_Fortran(energy-levels PRIVATE core)
install(TARGETS energy-levels DESTINATION bin/ COMPONENT energy-levels)
