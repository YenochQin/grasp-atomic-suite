! Reset the angular diagnostics. The entry point returns before the interactive prompts.
module configure_debug_output_interface
    use input_error_handling, only: flush_answer_prompt, separate_answer
    implicit none (type, external)

    ! Module interface
    private
    public :: configure_debug_output
contains

    subroutine configure_debug_output (debug_output_enabled, default_debug_path)
        ! Module dependencies
        use debug_output_settings, only: angular_debug_unit
        use debug_output_settings, only: angular_debug_flags, general_debug_flags
        use calculation_input_defaults, only: nondefault_options_flag
        use standard_io_units, only: stderr_unit
        use yes_no_input, only: read_yes_no
        use mpi_io_errors, only: terminal_abort => abort_input_mpi
        use file_open, only: open_calculation_file
        implicit none (type, external)

        ! Arguments
        logical :: debug_output_enabled
        character(len=*) :: default_debug_path

        ! Local declarations
        integer :: debug_flag_index, open_status
        character(len = len (default_debug_path)) :: debug_file_path
        character(len=11) :: file_form
        character(len=3) :: file_status
        ! Initialize the diagnostic output flags.
        do debug_flag_index = 1, 5
            angular_debug_flags(debug_flag_index) = .false.
            general_debug_flags(debug_flag_index) = .false.
        end do
        return
        if (nondefault_options_flag == 0) then
            return
        end if

        debug_output_enabled = read_yes_no("Generate debug printout? (y/n)", abort_handler=terminal_abort)
        if (debug_output_enabled) then
            ! Create a new formatted file on the configured angular debug unit.
            file_form = "FORMATTED"
            file_status = "NEW"
            write (stderr_unit,*) "File ", default_debug_path," will be created as the"    &
                &,                 " rangular debug File; "
            write (stderr_unit,*) " enter another file name if this is not "     &
                &,                 "acceptable; null otherwise:"
            call flush_answer_prompt()
            read (*,"(A)") debug_file_path
            call separate_answer()
            if (len_trim (debug_file_path) == 0) debug_file_path = default_debug_path
            do
                call open_calculation_file (angular_debug_unit, debug_file_path, file_form, file_status, open_status)
                if (open_status == 0) exit
                do
                    write (stderr_unit,*) "Enter a name for the rangular debug"&
                        &,                    " file that is to be created:"
                    call flush_answer_prompt()
                    read (*,"(A)") debug_file_path
                    call separate_answer()
                    if (len_trim(debug_file_path) /= 0) exit
                end do
            end do
            ! Read the general output options.
            general_debug_flags(1) = read_yes_no("Print out the machine constants used? (y/n)", abort_handler=terminal_abort)
            ! Set options for angular modules
            angular_debug_flags(1) = read_yes_no("Printout from LODCSL? (Not used) (y/n)", abort_handler=terminal_abort)
            angular_debug_flags(2) = read_yes_no("Print out T coefficients? (y/n)", abort_handler=terminal_abort)
            angular_debug_flags(3) = read_yes_no("Print out Coulomb V coefficients? (y/n)", abort_handler=terminal_abort)
            angular_debug_flags(4) = read_yes_no("Print out sparse matrix definition arrays? (y/n)", abort_handler=terminal_abort)

        end if
        return
    end subroutine configure_debug_output
end module configure_debug_output_interface
