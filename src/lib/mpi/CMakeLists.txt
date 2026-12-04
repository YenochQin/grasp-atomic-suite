add_library(mpi_module STATIC
    mpi_csf_block_input.f90
    mpi_csf_collectives.f90
    mpi_shared_csf_descriptors.f90
    mpi_csf_basis_input.f90
    mpi_rmcdhf_csf_input.f90
    mpi_io_errors.f90
    mpi_element_counts.f90
    mpi_indexed_mcp.f90
    mpi_mcp_calculation_input.f90
    mpi_state.f90
    mpi_runtime.f90
    mpi_run_logging.f90
    mpi_utilities.f90
    mpi_reuse_checksum.f90
    mpi_work_paths.f90
    mpi_calculation_state.f90
    mpi_initial_eigenvectors.f90
    mpi_radial_wavefunction_reader.f90
    mpi_nucleus_input.f90
    mpi_radial_wavefunction_file.f90
    mpi_sparse_matrix_product.f90
    mpi_change_directory.f90
    mpi_current_directory.f90
    mpi_make_directory.f90
)
setup_fortran_modules(mpi_module)
target_link_libraries_Fortran(mpi_module PRIVATE grasp_shared core)
target_link_libraries(mpi_module PUBLIC MPI::MPI_Fortran)
install(TARGETS mpi_module DESTINATION lib/)
