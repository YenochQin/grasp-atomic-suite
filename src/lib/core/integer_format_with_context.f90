! Convert an integer to text and include the caller name if the output buffer is too short.
module integer_format_with_context
    implicit none (type, external)

    ! Module interface
    private
    public :: format_integer_with_context
contains
    subroutine format_integer_with_context(integer_value, number_text, text_length, caller_name)
        ! Module dependencies
        use integer_format, only: integer_decimal_text
        use, intrinsic :: iso_fortran_env, only: error_unit
        implicit none (type, external)

        ! Arguments
        integer, intent(in) :: integer_value
        integer, intent(out) :: text_length
        character, intent(inout) :: number_text*(*)
        character, intent(in) :: caller_name*(*)

        character(len=range(integer_value)+2) :: integer_text

        integer_text = integer_decimal_text(integer_value)
        text_length = len_trim(integer_text)
        if (text_length > len(number_text)) then
            write (error_unit, *) "format_integer_with_context: number_text is too short. (from:", caller_name, ")"
            error stop
        end if
        number_text(:text_length) = integer_text(:text_length)
    end subroutine format_integer_with_context
end module integer_format_with_context
