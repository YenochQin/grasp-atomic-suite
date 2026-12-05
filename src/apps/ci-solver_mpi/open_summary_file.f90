module open_summary_file_interface
    implicit none (type, external)

    ! Module interface
    private
    public :: open_summary_file
contains

    ! Open the state-specific CI summary file.
    subroutine open_summary_file(state_path_prefix)
        ! Module dependencies
        use calculation_file_units, only: summary_output_unit
        implicit none (type, external)

        ! Arguments
        character(len=*) , intent(in) :: state_path_prefix

        open (newunit=summary_output_unit, file=trim(state_path_prefix)//".cisum", form="formatted", &
            status="unknown", position="rewind")

        return
    end subroutine open_summary_file
end module open_summary_file_interface
