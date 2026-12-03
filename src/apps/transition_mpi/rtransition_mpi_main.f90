! Calculate radiative multipole transitions using MPI-distributed angular contributions.
! Use orbitals transformed by biorthtransform so the two orbital sets are biorthogonal.
! Written by Per Jonsson,   Department of Computer Science
!                         Vanderbilt University, USA
!
! Modified by Gediminas Gaigalas for new spin-angular integration
! and for reducing usage of CPU memory.        NIST, October 2017
program rtransition_mpi_main
    ! Module dependencies
    use, intrinsic :: iso_fortran_env, only: int64, output_unit
    use nucleus_data_format, only: nucleus_data_filename
    use calculation_input_defaults, only: input_mixing_file_kind, nondefault_options_flag, angular_output_dump_flag
    use yes_no_input, only: read_yes_no
    use machine_constants, only: initialize_machine_constants
    use physical_constants, only: initialize_physical_constants

    ! Procedure interfaces
    use calculation_state_files, only: state_name_length
    use mpi_calculation_state, only: read_mpi_state_pair
    use merge_transition_csf_bases_interface, only: merge_transition_csf_bases

    use read_transition_options_interface, only: read_transition_options

    ! Module dependencies
    use log_factorial_table, only: initialize_log_factorial_table

    ! Procedure interfaces
    use transition_strengths, only: calculate_oscillator_strengths

    ! Module dependencies
    use mpi_state, only: mpi_barrier, mpi_bcast, mpi_comm_world, mpi_error_code, mpi_integer, mpi_process_count, mpi_rank, &
        processor_name, processor_name_length

    use program_banners, only: transition_banner
    use mpi_utilities, only: initialize_mpi_runtime_with_status
    use mpi_utilities, only: finish_mpi_application
    use mpi_nucleus_input, only: read_mpi_nucleus_data
    use biorthogonal_state_files, only: biorthogonal_pair, files_for_biorthogonal_pair, &
        validate_biorthogonal_input, release_biorthogonal_lock
    use transition_basis_blocks, only: transition_csf_basis_ids
    use mpi_io_errors, only: abort_input_mpi
    implicit none (type, external)
    integer :: ntest
    integer(int64) :: start_clock_count
    logical :: yes
    character(state_name_length+1) :: name(2)
    character(len=128) :: startup_directory, permanent_directory, scratch_directory
    character(len(startup_directory)+1+len(name)) :: fullname(2)
    type(biorthogonal_pair) :: pair

    ! Initialize MPI and set up the I/O and scratch directories.
    call initialize_mpi_runtime_with_status (mpi_rank, mpi_process_count, processor_name, processor_name_length, &
        & start_clock_count,           &
        startup_directory, permanent_directory, scratch_directory, "RTRANSITION_MPI", banner=transition_banner)
    print*, scratch_directory , " = tmpdir"


    ntest = 1001

    if (mpi_rank == 0) then
        write (output_unit, *)
        write (output_unit, *) " Default settings?"
        yes = read_yes_no()
        write (output_unit, *)
        if (yes) then
            nondefault_options_flag = 0
            angular_output_dump_flag = 1
        else
            nondefault_options_flag = 1
            write (output_unit, *) " Dump angular data to file?"
            yes = read_yes_no()
            if (yes) then
                angular_output_dump_flag = 1
            else
                angular_output_dump_flag = 0
            end if
        end if
        write (output_unit, *)
        write (output_unit, *) " Input from a CI calculation?"
        yes = read_yes_no()
        write (output_unit, *)
        if (yes) then
            input_mixing_file_kind = 0
        else
            input_mixing_file_kind = 1
        end if
    end if   !myid=0
    call mpi_bcast (nondefault_options_flag,1,mpi_integer,0,mpi_comm_world,mpi_error_code)
    call mpi_bcast (angular_output_dump_flag,1,mpi_integer,0,mpi_comm_world,mpi_error_code)
    call mpi_bcast (input_mixing_file_kind,1,mpi_integer,0,mpi_comm_world,mpi_error_code)
    ! start
    ! end
    !
    ! Initialize machine-dependent constants.
    call initialize_machine_constants
    ! Initialize physical constants.
    call initialize_physical_constants
    ! Obtain the names of the initial and final state files
    call read_mpi_state_pair(name)
    fullname(1) = trim(startup_directory) // "/" // trim(name(1))
    fullname(2) = trim(startup_directory) // "/" // trim(name(2))
    ! Load and align the initial and final CSF bases in memory.
    if (mpi_rank == 0) then
        print*,"FULLNAME1=",fullname(1)
        print*,"FULLNAME2=",fullname(2)
    end if

    call merge_transition_csf_bases (fullname)
    pair = files_for_biorthogonal_pair(name, input_mixing_file_kind == 0, startup_directory)
    if (mpi_rank == 0) call validate_biorthogonal_input(pair, name, transition_csf_basis_ids, abort_input_mpi)
    call mpi_barrier(mpi_comm_world, mpi_error_code)
    !
    !
    !
    !
    ! Read the nuclear parameters from nucleus.nml.
    call read_mpi_nucleus_data(trim(startup_directory)//"/"//nucleus_data_filename)

    ! Get the remaining information
    call read_transition_options (pair%sides)
    ! Initialize the log-factorial table for angular algebra.
    call initialize_log_factorial_table
    ! Proceed with the transition calculation
    call calculate_oscillator_strengths(name, pair%sides, signed_elements=.false., &
        process_layout=[mpi_process_count, mpi_rank], reduce_amplitudes=sum_transition_amplitudes, &
        report_directory=startup_directory)

    call finish_mpi_application (mpi_rank, start_clock_count, "RTRANSITION_MPI")
    if (mpi_rank == 0) call release_biorthogonal_lock(pair)

contains
    subroutine sum_transition_amplitudes(primary, babushkin)
        use, intrinsic :: iso_fortran_env, only: real64
        use mpi_state, only: mpi_allreduce, mpi_comm_world, mpi_double_precision, mpi_error_code, mpi_sum
        real(real64), intent(inout) :: primary, babushkin
        real(real64) :: local_primary, local_babushkin
        local_primary = primary
        local_babushkin = babushkin
        call mpi_allreduce(local_primary, primary, 1, mpi_double_precision, mpi_sum, mpi_comm_world, mpi_error_code)
        call mpi_allreduce(local_babushkin, babushkin, 1, mpi_double_precision, mpi_sum, mpi_comm_world, mpi_error_code)
    end subroutine sum_transition_amplitudes
end program rtransition_mpi_main
