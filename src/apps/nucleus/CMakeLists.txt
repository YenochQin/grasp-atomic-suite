add_executable(nucleus nucleus_main.f90)
target_link_libraries_Fortran(nucleus PRIVATE core)
install(TARGETS nucleus DESTINATION bin/)
