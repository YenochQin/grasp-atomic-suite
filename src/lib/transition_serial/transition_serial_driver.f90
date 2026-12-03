! Calculate and report radiative multipole transitions from biorthogonal wavefunctions.
! Use orbitals transformed by biorthtransform so the two orbital sets are biorthogonal.
! Written by Per Jonsson,   Department of Computer Science
!                         Vanderbilt University, USA
!
! Modified by Gediminas Gaigalas for new spin-angular integration
! and for reducing usage of CPU memory.        NIST, October 2017
module transition_serial_driver
    implicit none (type, external)
    private
    public :: run_serial_transition
contains
    subroutine run_serial_transition(signed_elements)
        ! Module dependencies
        use, intrinsic :: iso_fortran_env, only: int64, output_unit
        use nucleus_data_format, only: nucleus_data_filename
        use calculation_input_defaults, only: input_mixing_file_kind, nondefault_options_flag, angular_output_dump_flag
        use debug_output_settings, only: rmcdhf_debug_flags
        use yes_no_input, only: read_yes_no
        use machine_constants, only: initialize_machine_constants
        use physical_constants, only: initialize_physical_constants

        ! Procedure interfaces
        use calculation_state_files, only: state_name_length, read_state_pair
        use merge_transition_csf_bases_interface, only: merge_transition_csf_bases

        use read_transition_options_interface, only: read_transition_options

        ! Module dependencies
        use log_factorial_table, only: initialize_log_factorial_table

        ! Procedure interfaces
        use transition_strengths, only: calculate_oscillator_strengths

        ! Module dependencies
        use program_banners, only: transition_banner
        use run_timer, only: begin_run_timer, finish_run_timer
        use biorthogonal_state_files, only: biorthogonal_pair, files_for_biorthogonal_pair, &
            validate_biorthogonal_input, release_biorthogonal_lock
        use transition_basis_blocks, only: transition_csf_basis_ids
        implicit none (type, external)
        logical, intent(in) :: signed_elements
        integer(int64) :: start_clock_count
        logical :: yes
        character(state_name_length+1) :: name(2)
        character(len=128) :: nucleus_file_path

        type(biorthogonal_pair) :: pair

        call begin_run_timer (start_clock_count, "RTRANSITION", banner=transition_banner)
        nucleus_file_path = nucleus_data_filename
        write(*,*) "This program computes transition parameters from"
        write(*,*) "transformed wave functions"
        write(*,*) "Inputs: nucleus.nml, both descriptors, and biorth/<initial>/<final>/<mcdhf|ci>/."
        write(*,*) "Same-state transitions read the original .wfn and .mix or .cimix."
        write(*,*) "              optional, matching *.lsj.labels reports"
        write(*,*) "              <length>.name1.name2.rtransition.<multipole>.angular.cache (optional angular files)"
        if (signed_elements) then
            write(*,*) "Output file: name1.name2.{mcdhf,ci}.transition.phase.csv"
        else
            write(*,*) "Output file: name1.name2.{mcdhf,ci}.transition.csv"
        end if
        write(*,*) "              <length>.name1.name2.rtransition.<multipole>.angular.cache (angular files)         "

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
        ! start
        rmcdhf_debug_flags = .false.
        ! end
        !
        ! Initialize machine-dependent constants.
        call initialize_machine_constants
        ! Initialize physical constants.
        call initialize_physical_constants
        ! Obtain the names of the initial and final state files
        call read_state_pair(name(1), name(2))
        ! Load and align the initial and final CSF bases in memory.
        call merge_transition_csf_bases (name)
        pair = files_for_biorthogonal_pair(name, input_mixing_file_kind == 0, ".")
        call validate_biorthogonal_input(pair, name, transition_csf_basis_ids)
        !   Get the remaining information
        call read_transition_options (nucleus_file_path, pair%sides)
        ! Initialize the log-factorial table for angular algebra.
        call initialize_log_factorial_table
        ! Proceed with the transition calculation
        call calculate_oscillator_strengths(name, pair%sides, signed_elements)

        call release_biorthogonal_lock(pair)
        call finish_run_timer (start_clock_count, "RTRANSITION")
    end subroutine run_serial_transition
end module transition_serial_driver
