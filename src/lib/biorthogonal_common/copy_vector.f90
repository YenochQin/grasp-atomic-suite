module copy_vector_interface
    implicit none (type, external)

    ! Module interface
    private
    public :: copy_vector
contains

    subroutine copy_vector(source_vector, destination_vector, vector_length)
        ! Module dependencies
        use, intrinsic :: iso_fortran_env, only: real64
        implicit none (type, external)

        ! Arguments
        integer, intent(in) :: vector_length
        real(real64), intent(in)  :: source_vector(vector_length)
        real(real64), intent(out) :: destination_vector(vector_length)
        destination_vector(:vector_length) = source_vector(:vector_length)
        return
    end subroutine copy_vector
end module copy_vector_interface
