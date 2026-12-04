module sum_integer_vector_interface
    implicit none (type, external)

    ! Module interface
    private
    public :: sum_integer_vector
contains

    ! Sum elements of integer array
    integer function sum_integer_vector (integer_values, element_count)
        implicit none (type, external)

        ! Arguments
        integer, intent(in) :: element_count
        integer, intent(in) :: integer_values(*)

        ! Local declarations
        integer :: vector_sum

        vector_sum = 0
        vector_sum = sum(integer_values(:element_count))
        sum_integer_vector = vector_sum
        return
    end function sum_integer_vector
end module sum_integer_vector_interface
