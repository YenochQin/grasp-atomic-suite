module vector_inner_product_interface
    implicit none (type, external)

    ! Module interface
    private
    public :: vector_inner_product
contains

    real(real64) function vector_inner_product (first_vector, second_vector, vector_length)
        ! Module dependencies
        use, intrinsic :: iso_fortran_env, only: real64
        implicit none (type, external)

        ! Arguments
        integer, intent(in) :: vector_length
        real(real64), intent(in) :: first_vector(*)
        real(real64), intent(in) :: second_vector(*)

        ! Local declarations
        vector_inner_product = dot_product(first_vector(:vector_length),second_vector(:vector_length))
        return
    end function vector_inner_product
end module vector_inner_product_interface
