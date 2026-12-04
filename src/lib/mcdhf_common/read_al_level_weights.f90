module read_al_level_weights_interface
    use input_error_handling, only: abort_input, fail_input_answer
    implicit none (type, external)

    ! Module interface
    private
    public :: read_al_level_weights
contains

    ! Normalize equal, 2J+1 or positive user-supplied CSF weights to unit sum.
    ! The MPI caller reads on rank zero and broadcasts the normalized vector.
    subroutine read_al_level_weights(csf_count, level_weights, abort_handler)
        ! Module dependencies
        use, intrinsic :: iso_fortran_env, only: real64
        use standard_io_units, only: stderr_unit, stdin_unit

        ! Procedure interfaces
        use basis_csf_two_j_plus_one_interface, only: basis_csf_two_j_plus_one
        implicit none (type, external)

        ! Arguments
        integer :: prompt_attempt
        integer , intent(in) :: csf_count
        real(real64), intent(inout) :: level_weights(csf_count)
        procedure(abort_input), optional :: abort_handler

        ! Local declarations
        integer :: weight_index, weighting_mode, read_status
        character(*), parameter :: weighting_question = "Level weights (1 equal, 5 statistical, 9 user-defined)?"
        real(real64) :: weight_sum, statistical_weight

        ! Retry invalid weighting modes up to ten attempts.

        do prompt_attempt = 1, 10
            write (stderr_unit, "(a)") weighting_question
            flush (stderr_unit)
            read (stdin_unit, *, iostat=read_status) weighting_mode
            if (read_status /= 0) call fail_input_answer(read_status, weighting_question, abort_handler)
            write (stderr_unit, "(a)") ""
            if (weighting_mode==1 .or. weighting_mode==5 .or. weighting_mode==9) exit
            write (stderr_unit, "(2x,a)") "Enter 1, 5 or 9."
        end do

        if (prompt_attempt > 10) call fail_input_answer(0, weighting_question, abort_handler)

        select case (weighting_mode)
        case (1)
            level_weights = 1.0_real64
            weight_sum = dble(csf_count)
        case (5)                                   ! Standard weight
            weight_sum = 0.0_real64
            do weight_index = 1, csf_count
                statistical_weight = dble(basis_csf_two_j_plus_one(weight_index))
                level_weights(weight_index) = statistical_weight
                weight_sum = weight_sum + statistical_weight
            end do
        case (9)                                   ! User-input weight
            do
                write (stderr_unit, "(a,i0,a)") "Enter the relative weights of the ", csf_count, " levels."
                flush (stderr_unit)
                read (stdin_unit, *, iostat=read_status) (level_weights(weight_index),weight_index=1,csf_count)
                if (read_status /= 0) call fail_input_answer(read_status, "relative level weights", abort_handler)
                write (stderr_unit, "(a)") ""

                weight_sum = 0.0_real64
                do weight_index = 1, csf_count
                    if (level_weights(weight_index) <= 0.0_real64) then
                        write (stderr_unit, *) "Weights must exceed 0;"
                        exit
                    else
                        weight_sum = weight_sum + level_weights(weight_index)
                    end if
                end do
                if (weight_index > csf_count) exit
            end do

        case default
            write (stderr_unit, *) "Impossible ! Because it was guarded"
            error stop
        end select

        weight_sum = 1.0_real64/weight_sum
        level_weights = weight_sum*level_weights

        return
    end subroutine read_al_level_weights
end module read_al_level_weights_interface
