module open_summary_file_interface
    implicit none (type, external)

    ! Module interface
    private
    public :: open_summary_file
contains

    ! Open the formatted hyperfine result files.
    subroutine open_summary_file(state_name, mixing_file_kind)
        ! Module dependencies
        use, intrinsic :: iso_fortran_env, only: output_unit
        use calculation_file_units, only: hyperfine_output_unit, summary_output_unit
        use file_open, only: open_calculation_file
        implicit none (type, external)

        ! Arguments
        integer, intent(in) :: mixing_file_kind
        character(*), intent(in) :: state_name

        ! Local declarations
        integer   :: state_name_first_blank, open_status
        character :: diagonal_report_path*256, off_diagonal_report_path*256, report_file_form*11, report_file_status*3
        state_name_first_blank = index(state_name," ")
        if (mixing_file_kind == 0) then
            diagonal_report_path = state_name(1:state_name_first_blank-1)//".cihyperfine"
            off_diagonal_report_path = state_name(1:state_name_first_blank-1)//".cihyperfine.off-diagonal"
        else
            diagonal_report_path = state_name(1:state_name_first_blank-1)//".hyperfine"
            off_diagonal_report_path = state_name(1:state_name_first_blank-1)//".hyperfine.off-diagonal"
        end if
        report_file_form = "FORMATTED"
        report_file_status = "NEW"
        call open_calculation_file (hyperfine_output_unit, diagonal_report_path, report_file_form, report_file_status, open_status)
        if (open_status /= 0) then
            write (output_unit, *) "Error when opening", diagonal_report_path
            stop
        end if
        call open_calculation_file (summary_output_unit, off_diagonal_report_path, report_file_form, report_file_status, &
            & open_status)
        if (open_status /= 0) then
            write (output_unit, *) "Error when opening", off_diagonal_report_path
            stop
        end if
        return
    end subroutine open_summary_file
end module open_summary_file_interface
