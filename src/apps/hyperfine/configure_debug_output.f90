! Set diagnostic output options for the calculation.
module configure_debug_output_interface
    use input_error_handling, only: flush_answer_prompt, separate_answer
    implicit none (type, external)

    ! Module interface
    private
    public :: configure_debug_output
contains

    subroutine configure_debug_output(default_debug_path)
        ! Module dependencies
        use, intrinsic :: iso_fortran_env, only: output_unit
        use debug_output_settings, only: angular_debug_unit
        use debug_output_settings, only: angular_debug_flags, general_debug_flags, rmcdhf_debug_flags
        use calculation_input_defaults, only: nondefault_options_flag
        use yes_no_input, only: read_yes_no
        use file_open, only: open_calculation_file
        implicit none (type, external)

        ! Arguments
        character(*), intent(in) :: default_debug_path

        ! Local declarations
        integer   :: open_status
        logical   :: prompt_answer
        logical :: enable_debug_output
        logical :: enable_radial_output
        logical :: enable_angular_output
        character :: debug_file_path*256, debug_file_form*11, debug_file_status*3
        ! Initialize the diagnostic output flags.
        angular_debug_flags = .false.
        general_debug_flags = .false.
        rmcdhf_debug_flags = .false.
        if (nondefault_options_flag == 0) return

        enable_debug_output = read_yes_no("Generate debug printout? (y/n)")
        if (enable_debug_output) then
            ! Open the formatted diagnostic file.
            debug_file_form = "FORMATTED"
            debug_file_status = "NEW"
            write (output_unit, *) "File  ", default_debug_path, "  will be created as the"
            write (output_unit, *) " debug printout file; enter another"
            write (output_unit, *) " file name if this is not acceptable;"
            write (output_unit, *) " null otherwise:"
            call flush_answer_prompt()
            read (*, "(A)") debug_file_path
            call separate_answer()
            if (len_trim(debug_file_path) == 0) debug_file_path = default_debug_path
            do
                call open_calculation_file (angular_debug_unit, debug_file_path, debug_file_form, debug_file_status, open_status)
                if (open_status == 0) exit
                do
                    write (output_unit, *) "Enter a name for the debug printout"
                    write (output_unit, *) " file that is to be created:"
                    call flush_answer_prompt()
                    read (*, "(A)") debug_file_path
                    call separate_answer()
                    if (len_trim(debug_file_path) /= 0) exit
                end do
            end do
            ! Read the general output options.
            prompt_answer = read_yes_no("Print out the machine constants used? (y/n)")
            if (prompt_answer) general_debug_flags(1) = .true.
            prompt_answer = read_yes_no("Print out the physical constants used? (y/n)")
            if (prompt_answer) general_debug_flags(2) = .true.
            ! Set options for radial modules
            enable_radial_output = read_yes_no("Printout from radial modules? (y/n)")
            if (enable_radial_output) then
                prompt_answer = read_yes_no("Printout from RADGRD? (y/n)")
                if (prompt_answer) rmcdhf_debug_flags(1) = .true.
                prompt_answer = read_yes_no("Printout from NUCPOT? (y/n)")
                if (prompt_answer) rmcdhf_debug_flags(2) = .true.
                prompt_answer = read_yes_no("Printout from LODRWF? (y/n)")
                if (prompt_answer) rmcdhf_debug_flags(3) = .true.
            end if
            ! Set options for angular modules
            enable_angular_output = read_yes_no("Printout from angular modules? (y/n)")
            if (enable_angular_output) then
                prompt_answer = read_yes_no("Printout from LODCSL? (y/n)")
                if (prompt_answer) angular_debug_flags(1) = .true.
                prompt_answer = read_yes_no("Print out T coefficients? (y/n)")
                if (prompt_answer) angular_debug_flags(2) = .true.
            end if
        end if
        return
    end subroutine configure_debug_output
end module configure_debug_output_interface
