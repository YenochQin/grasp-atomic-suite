program nucleus_data_mpi_probe
    use, intrinsic :: iso_fortran_env, only: real64
    use mpi_f08, only: mpi_comm_rank, mpi_comm_world, mpi_finalize, mpi_init
    use mpi_nucleus_input, only: read_mpi_nucleus_data
    use mpi_state, only: mpi_rank
    use atomic_calculation_state, only: electron_mass_u, femtometer_to_bohr, nuclear_charge, nuclear_mass_in_electron_masses
    use nuclear_model_parameters_state, only: nuclear_model_parameter_count, nuclear_model_parameters
    use isotope_properties, only: nuclear_spin, nuclear_magnetic_dipole_moment, nuclear_electric_quadrupole_moment
    implicit none (type, external)
    integer :: path_length
    character(:), allocatable :: path

    call mpi_init()
    call mpi_comm_rank(mpi_comm_world, mpi_rank)
    call get_command_argument(1, length=path_length)
    allocate(character(path_length) :: path)
    call get_command_argument(1, path)
    ! Workers are deliberately given a path that does not exist.
    if (mpi_rank /= 0) path = path//".worker"
    electron_mass_u = 1.0_real64
    femtometer_to_bohr = 1.0_real64
    call read_mpi_nucleus_data(path)
    write (*, '(2(i0,1x),7(1x,es24.16e3))') mpi_rank, nuclear_model_parameter_count, nuclear_charge, &
        nuclear_mass_in_electron_masses, nuclear_model_parameters, nuclear_spin, nuclear_magnetic_dipole_moment, &
        nuclear_electric_quadrupole_moment
    call mpi_finalize()
end program nucleus_data_mpi_probe
