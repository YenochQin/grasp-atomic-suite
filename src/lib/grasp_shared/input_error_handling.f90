! Reports input failures and invokes the caller's abort handler when provided.
module input_error_handling
    ! Module dependencies
    use, intrinsic :: iso_fortran_env, only: error_unit, output_unit, iostat_end
    implicit none (type, external)

    ! Module interface
    private
    public :: fail_input_io, fail_input_answer, abort_input
    public :: flush_answer_prompt, separate_answer

    ! Procedure interfaces
    abstract interface
        subroutine abort_input()
            implicit none (type, external)
        end subroutine abort_input
    end interface

contains

    subroutine flush_answer_prompt()
        flush(output_unit)
        flush(error_unit)
    end subroutine flush_answer_prompt

    subroutine separate_answer()
        write(error_unit, "(a)") ""
    end subroutine separate_answer

    subroutine fail_input_answer(status, question, abort_handler)
        integer, intent(in) :: status
        character(*), intent(in) :: question
        procedure(abort_input), optional :: abort_handler

        select case (status)
        case (iostat_end)
            write(error_unit, "(a)") "Error [Input] Unexpected end of input while reading "//trim(question)
        case (0)
            write(error_unit, "(a)") "Error [Input] No valid answer for "//trim(question)
        case default
            write(error_unit, "(a,i0,a)") "Error [Input] Could not read "//trim(question)//" (iostat=", status, ")"
        end select
        flush(error_unit)
        if (present(abort_handler)) call abort_handler()
        error stop 1
    end subroutine fail_input_answer

    subroutine fail_input_io(status, unit, context, abort_handler)
        ! Arguments
        integer, intent(in) :: status, unit
        character(*), intent(in) :: context
        procedure(abort_input), optional :: abort_handler

        ! Local declarations
        integer :: inquiry_status
        logical :: unit_is_open, unit_has_name
        character(1024) :: input_file_path

        ! A zero status identifies a caller-reported validation failure.
        if (status == 0) then
            write(error_unit, "(a,a,a,i0,a)") "Error [Input] Input I/O failure: ", trim(context), &
                "; unit=", unit, "; input validation failure"
        else
            write(error_unit, "(a,a,a,i0,a,i0)") "Error [Input] Input I/O failure: ", trim(context), &
                "; unit=", unit, "; iostat=", status
        end if
        ! A failed OPEN has no unit to inquire about.
        if (unit /= -1) then
            inquire(unit=unit, opened=unit_is_open, named=unit_has_name, name=input_file_path, iostat=inquiry_status)
            if (inquiry_status == 0) then
                if (unit_is_open) then
                    if (unit_has_name) write(error_unit, "(a,a)") "Input file: ", trim(input_file_path)
                end if
            end if
        end if
        flush(error_unit)
        if (present(abort_handler)) call abort_handler()
        error stop 1
    end subroutine fail_input_io

end module input_error_handling
