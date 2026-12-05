module rmcdhf_summary_file
    implicit none (type, external)

    ! Module interface
    private
    public :: open_summary_file
contains

    subroutine open_summary_file(file_path)
        ! Module dependencies
        use calculation_file_units, only: summary_output_unit
        use, intrinsic :: iso_fortran_env, only: error_unit
        implicit none (type, external)

        ! Arguments
        character, intent(in) :: file_path*(*)

        ! Local declarations
        integer :: open_status

        open (newunit=summary_output_unit, file=file_path, form="formatted", status="unknown", &
            position="rewind", iostat=open_status)
        if (open_status /= 0) then
            write (error_unit, *) "Error when opening ", file_path
            error stop
        end if

        return
    end subroutine open_summary_file
end module rmcdhf_summary_file
