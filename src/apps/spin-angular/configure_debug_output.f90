! Set diagnostic output options for the calculation.
module configure_debug_output_interface
    implicit none (type, external)

    ! Module interface
    private
    public :: configure_debug_output
contains

    ! This routine opens the  .dbg  file and sets the arrays that con-
    ! trol debug printout from the GENMCP program.
    !
    ! Written by Farid A Parpia. Last update: 08 Dec 1992
    ! Modified by Xinghong He. Last update: 03 Jul 1998
    !
    ! Used by mcpvu, mcpmpivu
    subroutine configure_debug_output (debug_output_enabled, default_debug_path)
        ! Module dependencies
        use debug_output_settings, only: angular_debug_unit
        use debug_output_settings, only: angular_coefficient_debug_flag, ibug2, ibug3, ldbpa, ldbpg
        use calculation_input_defaults, only: nondefault_options_flag
        use standard_io_units, only: stderr_unit
        use yes_no_input, only: read_yes_no
        use file_open, only: open_calculation_file
        implicit none (type, external)

        ! Arguments
        logical :: debug_output_enabled
        character(len=*) :: default_debug_path

        ! Local declarations
        integer :: debug_flag_index, open_status
        character(len = len (default_debug_path)) :: debug_file_path
        character(len=11) :: file_form
        character(len=3) :: file_status
        ! Initialize the diagnostic output flags.
        debug_output_enabled = .false.
        angular_coefficient_debug_flag = 0
        ibug2 = 0
        ibug3 = 0
        do debug_flag_index = 1, 5
            ldbpa(debug_flag_index) = .false.
            ldbpg(debug_flag_index) = .false.
        end do
        return        ! Skip these questions and return immediatel
        if (nondefault_options_flag == 0) then
            return
        end if

        write (stderr_unit,*) "Generate debug printout?"
        debug_output_enabled = read_yes_no ()
        if (debug_output_enabled) then
            ! The  .dbg  file is formatted; open it on unit 99
            file_form = "FORMATTED"
            file_status = "NEW"
            write (stderr_unit,*) "File ", default_debug_path," will be created as the"    &
                &,                 " rangular debug File; "
            write (stderr_unit,*) " enter another file name if this is not "     &
                &,                 "acceptable; null otherwise:"
            read (*,"(A)") debug_file_path
            if (len_trim (debug_file_path) == 0) debug_file_path = default_debug_path
            do
                call open_calculation_file (angular_debug_unit, debug_file_path, file_form, file_status, open_status)
                if (open_status == 0) exit
                do
                    write (stderr_unit,*) "Enter a name for the rangular debug"&
                        &,                    " file that is to be created:"
                    read (*,"(A)") debug_file_path
                    if (len_trim(debug_file_path) /= 0) exit
                end do
            end do
            ! Read the general output options.
            write (stderr_unit,*) " Print out the machine constants used?"
            ldbpg(1) = read_yes_no ()
            ! Set options for angular modules
            write (stderr_unit,*) " Printout from LODCSL? (Not used)"
            ldbpa(1) = read_yes_no ()
            write (stderr_unit,*) " Print out T coefficients?"
            ldbpa(2) = read_yes_no ()
            write (stderr_unit,*) " Print out Coulomb V coefficients?"
            ldbpa(3) = read_yes_no ()
            write (stderr_unit,*) " Print out sparse matrix definition arrays?"
            ldbpa(4) = read_yes_no ()

        end if
        return
    end subroutine configure_debug_output
end module configure_debug_output_interface
