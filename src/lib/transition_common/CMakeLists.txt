add_library(transition_common STATIC
    radiative_line_strengths.f90
    transition_angular_generation.f90
    transition_csf_contraction.f90
    transition_strengths.f90
    transition_level_pairs.f90
    transition_line_report.f90
    build_transition_bessel_functions.f90
    check_transition_mixing_coefficients.f90
    map_merged_orbitals.f90
    read_transition_mixing_coefficients.f90
    resize_transition_coefficient_arrays.f90
    resize_transition_integral_arrays.f90
    resize_transition_label_arrays.f90
    resize_transition_matrix_arrays.f90
    right_csf_intermediate_coupling.f90
    right_csf_parity.f90
    right_csf_subshell_occupation.f90
    right_csf_subshell_quantum_number.f90
    right_csf_two_j_plus_one.f90
    single_particle_transition_element.f90
    sort_transition_angular_coefficients.f90
    transition_angular_cache.f90
    transition_final_wavefunction_input.f90
    transition_initial_wavefunction_input.f90
    transition_output_cutoff.f90
)
target_link_libraries_Fortran(transition_common PRIVATE spin_angular core grasp_shared)

# Register archives, module directories and retirement in one install script.
# Installing the parent directory also executes its child's install script.
set(transition_refresh_script "${CMAKE_CURRENT_BINARY_DIR}/RefreshTransitionInstall.cmake")
configure_file("${PROJECT_SOURCE_DIR}/cmake/RefreshTransitionInstall.cmake" "${transition_refresh_script}" COPYONLY)
function(install_transition_libraries)
    foreach(library IN LISTS ARGV)
        install(CODE "set(transition_archive \"$<TARGET_FILE:${library}>\")
            set(transition_modules \"${Fortran_MODULE_DIRECTORY_root}/${library}\")
            include(\"${transition_refresh_script}\")")
    endforeach()
    install(TARGETS ${ARGV} DESTINATION lib/)
    foreach(library IN LISTS ARGV)
        setup_fortran_modules(${library})
    endforeach()
    retire_transition_text_modules()
endfunction()

if(GRASP_BUILD_SERIAL_APPS)
    add_subdirectory("../transition_serial" "${PROJECT_BINARY_DIR}/src/lib/transition_serial")
else()
    # Require a serial install to replace a legacy serial archive that still
    # contains the retired report routines.
    string(CONFIGURE [[
        set(serial_archive "$ENV{DESTDIR}${CMAKE_INSTALL_PREFIX}/lib/@CMAKE_STATIC_LIBRARY_PREFIX@transition_serial@CMAKE_STATIC_LIBRARY_SUFFIX@")
        if(EXISTS "${serial_archive}")
            execute_process(COMMAND "@CMAKE_AR@" t "${serial_archive}" OUTPUT_VARIABLE members
                COMMAND_ERROR_IS_FATAL ANY)
            if(members MATCHES "(load_(initial|final)_lsj_labels|write_lsj_transition_probability|write_transition_level_energies)\\.f90\\.o")
                message(FATAL_ERROR "Upgrade this prefix with GRASP_BUILD_SERIAL_APPS=ON to replace both transition archives.")
            endif()
        endif()
    ]] check_serial_archive @ONLY)
    install(CODE "${check_serial_archive}")
    install_transition_libraries(transition_common)
endif()
