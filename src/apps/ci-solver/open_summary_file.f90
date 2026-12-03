module open_summary_file_interface
    implicit none (type, external)

    ! Module interface
    private
    public :: open_summary_file
contains

    ! Open the state-specific CI summary file.
    subroutine open_summary_file(state_name)
        ! Module dependencies
        use calculation_file_units, only: summary_output_unit
        use file_open, only: open_calculation_file
        implicit none (type, external)

        ! Arguments
        character(len=*) , intent(in) :: state_name

        ! Local declarations
        integer :: first_blank_index, open_status

        first_blank_index = index(state_name," ")

        call open_calculation_file (summary_output_unit, state_name(1:first_blank_index-1)//".cisum", "FORMATTED", "UNKNOWN", &
            & open_status)

        return
    end subroutine open_summary_file
end module open_summary_file_interface
