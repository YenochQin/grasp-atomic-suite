! Open the optional text summary without overwriting an existing file.
module open_summary_file_interface
    use input_error_handling, only: flush_answer_prompt, separate_answer
    implicit none (type, external)

    ! Module interface
    private
    public :: open_summary_file
contains

    subroutine open_summary_file(default_summary_path)
        ! Module dependencies
        use calculation_file_units, only: summary_output_unit
        use standard_io_units, only: stderr_unit
        use file_open, only: open_calculation_file
        implicit none (type, external)

        ! Arguments
        character(len=*), intent(in) :: default_summary_path

        ! Local declarations
        integer :: open_status
        character :: summary_file_path*256, file_form*11, file_status*3
        file_form = "FORMATTED"
        file_status = "NEW"
        write (stderr_unit, "(3A)") "Summary file [", default_summary_path, "]:"
        call flush_answer_prompt()
        read (*, "(A)") summary_file_path
        call separate_answer()
        if (len_trim(summary_file_path) == 0) summary_file_path = default_summary_path
        do
            call open_calculation_file (summary_output_unit, summary_file_path, file_form, file_status, open_status)
            if (open_status == 0) exit
            do
                write (stderr_unit, "(A)") "Enter a new summary file name:"
                call flush_answer_prompt()
                read (*, "(A)") summary_file_path
                call separate_answer()
                if (len_trim(summary_file_path) > 0) exit
            end do
        end do
        return
    end subroutine open_summary_file
end module open_summary_file_interface
