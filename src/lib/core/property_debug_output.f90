! Reset property diagnostics and open formatted debug output when requested.
module property_debug_output
    use input_error_handling, only: flush_answer_prompt, separate_answer
    implicit none (type, external)

    ! Module interface
    private
    public :: configure_property_debug_output
contains

    subroutine configure_property_debug_output(application_name, default_file_path, &
        prompt_unit, debug_unit)
        ! Module dependencies
        use debug_output_settings, only: ldbpa, ldbpg, rmcdhf_debug_flags
        use calculation_input_defaults, only: nondefault_options_flag
        use yes_no_input, only: read_yes_no
        use file_open, only: open_calculation_file
        implicit none (type, external)

        character(*), intent(in) :: application_name, default_file_path
        integer, intent(in) :: prompt_unit
        integer, intent(inout) :: debug_unit

        ! Local declarations
        integer :: open_status
        logical :: yes
        character(256) :: file_path
        character(11), parameter :: form = "FORMATTED"
        character(3), parameter :: status = "NEW"
        ! Clear all shared debug flags even when the caller uses default settings.
        ldbpa = .false.
        ldbpg = .false.
        rmcdhf_debug_flags = .false.
        if (nondefault_options_flag == 0) return

        write (prompt_unit, *) "Generate debug printout?"
        yes = read_yes_no()
        if (yes) then
            write (prompt_unit, *) "File  "//default_file_path//"  will be created as the"
            write (prompt_unit, *) " "//application_name//" DeBuG Printout File; enter another"
            write (prompt_unit, *) " file name if this is not acceptable;"
            write (prompt_unit, *) " null otherwise:"
            call flush_answer_prompt()
            read (*, "(A)") file_path
            call separate_answer()
            if (len_trim(file_path) == 0) file_path = default_file_path
            do
                call open_calculation_file (debug_unit, file_path, form, status, open_status)
                if (open_status == 0) exit
                do
                    write (prompt_unit, *) "Enter a name for the "//application_name//" DeBuG Printout"
                    write (prompt_unit, *) " file that is to be created:"
                    call flush_answer_prompt()
                    read (*, "(A)") file_path
                    call separate_answer()
                    if (len_trim(file_path) /= 0) exit
                end do
            end do
            ! General diagnostics cover machine and physical constants.
            write (prompt_unit, *) " Print out the machine constants used?"
            yes = read_yes_no()
            if (yes) ldbpg(1) = .true.
            write (prompt_unit, *) " Print out the physical constants used?"
            yes = read_yes_no()
            if (yes) ldbpg(2) = .true.
            ! Radial diagnostics cover the grid, nuclear potential and orbital loading.
            write (prompt_unit, *) " Printout from radial modules?"
            yes = read_yes_no()
            if (yes) then
                write (prompt_unit, *) " Printout from RADGRD?"
                yes = read_yes_no()
                if (yes) rmcdhf_debug_flags(1) = .true.
                write (prompt_unit, *) " Printout from NUCPOT?"
                yes = read_yes_no()
                if (yes) rmcdhf_debug_flags(2) = .true.
                write (prompt_unit, *) " Printout from LODRWF?"
                yes = read_yes_no()
                if (yes) rmcdhf_debug_flags(3) = .true.
            end if
            ! Angular diagnostics cover CSF loading and two-electron V coefficients.
            write (prompt_unit, *) " Printout from angular modules?"
            yes = read_yes_no()
            if (yes) then
                write (prompt_unit, *) " Printout from LODCSL?"
                yes = read_yes_no()
                if (yes) ldbpa(1) = .true.
                write (prompt_unit, *) " Print out V coefficients?"
                yes = read_yes_no()
                if (yes) ldbpa(2) = .true.
            end if
        end if
        return
    end subroutine configure_property_debug_output
end module property_debug_output
