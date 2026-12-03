! Set diagnostic output options for the calculation.
module configure_debug_output_interface
    implicit none (type, external)

    ! Module interface
    private
    public :: configure_debug_output
contains

    subroutine configure_debug_output(default_debug_path)
        ! Module dependencies
        use debug_output_settings, only: angular_debug_unit
        use debug_output_settings, only: ldbpa, ldbpg, rmcdhf_debug_flags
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
        ldbpa = .false.
        ldbpg = .false.
        rmcdhf_debug_flags = .false.
        if (nondefault_options_flag == 0) return

        write (stderr_unit, "(A)") "Write a debug file?"
        enable_debug_option = read_yes_no()
        if (enable_debug_option) then
            file_form = "FORMATTED"
            file_status = "NEW"
            write (stderr_unit, "(3A)") "Debug file [", default_debug_path, "]:"
            read (*, "(A)") debug_file_path
            if (len_trim(debug_file_path) == 0) debug_file_path = default_debug_path
            do
                call open_calculation_file (angular_debug_unit, debug_file_path, file_form, file_status, open_status)
                if (open_status == 0) exit
                do
                    write (stderr_unit, "(A)") "Enter a new debug file name:"
                    read (*, "(A)") debug_file_path
                    if (len_trim(debug_file_path) > 0) exit
                end do
            end do
            write (stderr_unit, *) " Print out the machine constants used?"
            enable_debug_option = read_yes_no()
            if (enable_debug_option) ldbpg(1) = .true.
            write (stderr_unit, *) " Print out the physical constants used?"
            enable_debug_option = read_yes_no()
            if (enable_debug_option) ldbpg(2) = .true.
            write (stderr_unit, *) " Printout from RADGRD?"
            enable_debug_option = read_yes_no()
            if (enable_debug_option) rmcdhf_debug_flags(1) = .true.
            write (stderr_unit, *) " Printout from NUCPOT?"
            enable_debug_option = read_yes_no()
            if (enable_debug_option) rmcdhf_debug_flags(2) = .true.
            write (stderr_unit, *) " Printout from TFPOT?"
            enable_debug_option = read_yes_no()
            if (enable_debug_option) rmcdhf_debug_flags(26) = .true.
            write (stderr_unit, *) " Printout from LODCSL?"
            enable_debug_option = read_yes_no()
            if (enable_debug_option) ldbpa(1) = .true.
        end if
        return
    end subroutine configure_debug_output
end module configure_debug_output_interface
