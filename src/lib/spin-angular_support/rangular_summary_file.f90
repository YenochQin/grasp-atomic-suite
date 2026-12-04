module rangular_summary_file
    use input_error_handling, only: flush_answer_prompt, separate_answer
    implicit none (type, external)

    ! Module interface
    private
    public :: open_summary_file
contains

    ! Open a new formatted summary. A blank response selects the proposed path.
    subroutine open_summary_file(file_path)
        ! Module dependencies
        use calculation_file_units, only: summary_output_unit
        use standard_io_units, only: stderr_unit
        use file_open, only: open_calculation_file
        implicit none (type, external)

        ! Arguments
        character(len=*), intent(in) :: file_path

        ! Local declarations
        integer :: open_status
        character(len=120) :: output_file_path
        character(len=11) :: form
        character(len=3)  :: file_open_mode

        form = "FORMATTED"
        file_open_mode = "NEW"
        write (stderr_unit, *) "File ", file_path, " will be created as the", &
            " rangular summary file;"
        write (stderr_unit, *) "enter another file name if this is not ", &
            "acceptable; null otherwise:"
        call flush_answer_prompt()
        read (*, "(A)") output_file_path
        call separate_answer()
        if (len_trim(output_file_path) == 0) output_file_path = file_path
        do
            call open_calculation_file (summary_output_unit, output_file_path, form, file_open_mode, open_status)
            if (open_status == 0) exit
            do
                write (stderr_unit, *) "Enter a name for the rangular summary", &
                    " File that is to be created:"
                call flush_answer_prompt()
                read (*, "(A)") output_file_path
                call separate_answer()
                if (len_trim(output_file_path) /= 0) exit
            end do
        end do
        return
    end subroutine open_summary_file
end module rangular_summary_file
