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
        use debug_output_settings, only: angular_debug_unit
        use debug_output_settings, only: angular_debug_flags, general_debug_flags, rmcdhf_debug_flags
        use calculation_input_defaults, only: nondefault_options_flag
        use standard_io_units, only: stderr_unit
        use yes_no_input, only: read_yes_no
        use file_open, only: open_calculation_file
        implicit none (type, external)

        ! Arguments
        character(len=*), intent(in) :: default_debug_path

        ! Local declarations
        integer :: open_status
        logical :: enable_debug_option
        character :: debug_file_path*256, file_form*11, file_status*3
        angular_debug_flags = .false.
        general_debug_flags = .false.
        rmcdhf_debug_flags = .false.
        if (nondefault_options_flag == 0) return

        enable_debug_option = read_yes_no("Write a debug file? (y/n)")
        if (enable_debug_option) then
            file_form = "FORMATTED"
            file_status = "NEW"
            write (stderr_unit, "(3A)") "Debug file [", default_debug_path, "]:"
            call flush_answer_prompt()
            read (*, "(A)") debug_file_path
            call separate_answer()
            if (len_trim(debug_file_path) == 0) debug_file_path = default_debug_path
            do
                call open_calculation_file (angular_debug_unit, debug_file_path, file_form, file_status, open_status)
                if (open_status == 0) exit
                do
                    write (stderr_unit, "(A)") "Enter a new debug file name:"
                    call flush_answer_prompt()
                    read (*, "(A)") debug_file_path
                    call separate_answer()
                    if (len_trim(debug_file_path) > 0) exit
                end do
            end do
            enable_debug_option = read_yes_no("Print out the machine constants used? (y/n)")
            if (enable_debug_option) general_debug_flags(1) = .true.
            enable_debug_option = read_yes_no("Print out the physical constants used? (y/n)")
            if (enable_debug_option) general_debug_flags(2) = .true.
            enable_debug_option = read_yes_no("Printout from RADGRD? (y/n)")
            if (enable_debug_option) rmcdhf_debug_flags(1) = .true.
            enable_debug_option = read_yes_no("Printout from NUCPOT? (y/n)")
            if (enable_debug_option) rmcdhf_debug_flags(2) = .true.
            enable_debug_option = read_yes_no("Printout from TFPOT? (y/n)")
            if (enable_debug_option) rmcdhf_debug_flags(26) = .true.
            enable_debug_option = read_yes_no("Printout from LODCSL? (y/n)")
            if (enable_debug_option) angular_debug_flags(1) = .true.
        end if
        return
    end subroutine configure_debug_output
end module configure_debug_output_interface
