module read_eol_level_weights_interface
    use input_error_handling, only: flush_answer_prompt, separate_answer
    implicit none (type, external)

    ! Module interface
    private
    public :: read_eol_level_weights
contains

    ! Select and normalize the weights for the requested EOL states.
    subroutine read_eol_level_weights(nondefault_options_flag, selected_level_count, level_weights)
        ! Module dependencies
        use calculation_file_units, only: calculation_log_unit
        use, intrinsic :: iso_fortran_env, only: real64
        use standard_io_units, only: stderr_unit, stdin_unit
        implicit none (type, external)

        ! Arguments
        integer  :: nondefault_options_flag
        integer , intent(in) :: selected_level_count
        real(real64), intent(inout) :: level_weights(selected_level_count)

        ! Local declarations
        integer :: level_index, weighting_mode
        real(real64) :: weight_sum

        ! A single selected level has unit weight.

        if (selected_level_count == 1) then
            level_weights(1) = -1.0_real64
            return
        end if

        ! Select a weighting method for multiple levels.

        write (stderr_unit, *) "level weights (1 equal;  5 standard;  9 user)"

        ! Allow up to ten attempts to enter a supported weighting method.

        do level_index = 1, 10
            call flush_answer_prompt()
            read (stdin_unit, *) weighting_mode
            call separate_answer()
            if (weighting_mode==1 .or. weighting_mode==5 .or. weighting_mode==9) exit
            write (stderr_unit, *) "Input not correct, do it again. tried=", level_index
        end do

        if (nondefault_options_flag==0) then
            write(calculation_log_unit,*) weighting_mode,"! level weights"
        end if

        if (level_index > 10) error stop

        select case (weighting_mode)
        case (1)
            level_weights = -2.0_real64
        case (5)                                   ! Standard weight
            level_weights = -1.0_real64
        case (9)                                   ! User-input weight
            do
                write (stderr_unit, *) "Enter the (relative) weights of the", selected_level_count, &
                    " levels :"
                call flush_answer_prompt()
                read (stdin_unit, *) (level_weights(level_index),level_index=1,selected_level_count)
                call separate_answer()

                weight_sum = 0.0_real64
                do level_index = 1, selected_level_count
                    if (level_weights(level_index) <= 0.0_real64) then
                        write (stderr_unit, *) "Weights must exceed 0;"
                        exit
                    else
                        weight_sum = weight_sum + level_weights(level_index)
                    end if
                end do
                if (level_index > selected_level_count) exit
            end do

            if (nondefault_options_flag == 0) then
                write(calculation_log_unit,*) (level_weights(level_index), level_index = 1, selected_level_count)
            end if

            weight_sum = 1.0_real64/weight_sum
            level_weights = weight_sum*level_weights

        case default
            write (stderr_unit, *) "Impossible ! Because it was guarded"
            error stop
        end select

        return
    end subroutine read_eol_level_weights
end module read_eol_level_weights_interface
