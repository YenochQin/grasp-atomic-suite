! Check the isotope-file header, load its records, and close the file.
module isotope_data_input
    implicit none (type, external)

    ! Module interface
    private
    public :: read_isotope_data
contains
    subroutine read_isotope_data(isotope_file_path)
        ! Module dependencies
        use standard_io_units, only: stderr_unit
        use isotope_data_records, only: read_isotope_records
        implicit none (type, external)

        ! Arguments and local declarations
        integer :: isotope_input_unit
        character (len = *), intent(in) :: isotope_file_path
        character(len=14), parameter :: expected_file_header = "Atomic number:"
        integer           :: open_status, read_status
        logical           :: file_exists
        character(len=14) :: file_header
        open(newunit=isotope_input_unit, file=isotope_file_path, status="old", action="read", form="formatted", iostat=open_status)
        if (open_status /= 0) then
            inquire(file=isotope_file_path, exist=file_exists)
            if (file_exists) then
                write (stderr_unit, '(2a)') "Error opening isodata file: ", trim(isotope_file_path)
            else
                write (stderr_unit, '(3a)') "read_isotope_data- file: ", trim(isotope_file_path), " does not exist"
            end if
            flush(stderr_unit)
            error stop 1, quiet=.true.
        end if
        read (isotope_input_unit, "(A)", iostat=read_status) file_header
        if (read_status/=0 .or. file_header/=expected_file_header) then
            write (stderr_unit, *) "Not an ISOtope Data File;"
            close(isotope_input_unit)
            stop
        end if
        call read_isotope_records(isotope_input_unit)
        close(isotope_input_unit)

        return
    end subroutine read_isotope_data
end module isotope_data_input
