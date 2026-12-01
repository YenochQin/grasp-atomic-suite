! Select the phase of a CI root by its first largest component.
module ci_root_phase
    use, intrinsic :: iso_fortran_env, only: real64, error_unit
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
    use input_error_handling, only: abort_input
    implicit none (type, external)
    private
    public :: orient_ci_root

contains

    subroutine orient_ci_root(coefficients, block_index, root_index, stage, normalize, abort_handler)
        real(real64), intent(inout) :: coefficients(:)
        integer, intent(in) :: block_index, root_index
        character(*), intent(in) :: stage
        logical, intent(in) :: normalize
        procedure(abort_input), optional :: abort_handler
        integer :: i, dominant
        real(real64) :: magnitude, largest, squares, factor

        dominant = 0
        largest = 0.0_real64
        do i = 1, size(coefficients)
            magnitude = abs(coefficients(i))
            if (.not. ieee_is_finite(magnitude)) &
                call fail_root("Nonfinite CI vector", stage, block_index, root_index, abort_handler)
            if (magnitude > largest) then
                largest = magnitude
                dominant = i
            end if
        end do
        if (dominant == 0) call fail_root("Zero-norm CI vector", stage, block_index, root_index, abort_handler)

        if (normalize) then
            ! Rescale extreme amplitudes before squaring. A nonzero residual
            ! still has a direction even when all its squared components underflow.
            if (largest < sqrt(tiny(largest)) .or. largest >= sqrt(huge(largest)/size(coefficients))) then
                coefficients = coefficients / largest
            end if
            squares = 0.0_real64
            do i = 1, size(coefficients)
                squares = squares + coefficients(i)**2
            end do
            factor = sign(1.0_real64/sqrt(squares), coefficients(dominant))
            coefficients = factor * coefficients
        else if (coefficients(dominant) < 0.0_real64) then
            coefficients = -coefficients
        end if

    end subroutine orient_ci_root

    subroutine fail_root(reason, stage, block_index, root_index, abort_handler)
        character(*), intent(in) :: reason, stage
        integer, intent(in) :: block_index, root_index
        procedure(abort_input), optional :: abort_handler

        write(error_unit, "(4a,i0,a,i0)") reason, " after ", trim(stage), ", block ", block_index, ", root ", root_index
        flush(error_unit)
        if (present(abort_handler)) call abort_handler()
        error stop 1
    end subroutine fail_root
end module ci_root_phase
