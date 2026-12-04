module resize_transition_matrix_arrays_interface
    implicit none (type, external)

    ! Module interface
    private
    public :: resize_transition_matrix_arrays
contains

    ! Resize the packed integral labels, coefficient offsets and the parallel matrix work arrays.
    ! resize_mode 1 allocates, 2 doubles capacity while preserving values, and 3 deallocates.
    subroutine resize_transition_matrix_arrays(cached_first_orbital_indices, cached_second_orbital_indices, &
        cached_forward_babushkin_elements, cached_reverse_babushkin_elements, &
        cached_forward_coulomb_elements, cached_reverse_coulomb_elements, &
        cached_forward_magnetic_elements, cached_reverse_magnetic_elements, lab, nptr, matrix_element_capacity, resize_mode)
        ! Module dependencies
        use, intrinsic :: iso_fortran_env, only: output_unit
        use array_memory_management, only: alloc, dalloc, ralloc
        use, intrinsic :: iso_fortran_env, only: real64
        implicit none (type, external)

        ! Arguments
        integer  :: matrix_element_capacity
        integer , intent(in) :: resize_mode
        integer, pointer :: cached_first_orbital_indices(:), cached_second_orbital_indices(:), lab(:), nptr(:)
        real(real64), pointer :: cached_forward_babushkin_elements(:), cached_reverse_babushkin_elements(:), &
            cached_forward_coulomb_elements(:), cached_reverse_coulomb_elements(:), &
            cached_forward_magnetic_elements(:), cached_reverse_magnetic_elements(:)

        ! Local declarations
        integer :: new_capacity

        select case (resize_mode)
        case (1)
            matrix_element_capacity = 1
            call alloc (cached_first_orbital_indices, matrix_element_capacity, "JJA", "resize_transition_matrix_arrays")
            call alloc (cached_second_orbital_indices, matrix_element_capacity, "JJB", "resize_transition_matrix_arrays" )
            call alloc (cached_forward_babushkin_elements, matrix_element_capacity, &
                "HB1", "resize_transition_matrix_arrays")
            call alloc (cached_reverse_babushkin_elements, matrix_element_capacity, "HB2", "resize_transition_matrix_arrays")
            call alloc (cached_forward_coulomb_elements, matrix_element_capacity, "HC1", "resize_transition_matrix_arrays")
            call alloc (cached_reverse_coulomb_elements, matrix_element_capacity, "HC2", "resize_transition_matrix_arrays")
            call alloc (cached_forward_magnetic_elements, matrix_element_capacity, "HM1", "resize_transition_matrix_arrays")
            call alloc (cached_reverse_magnetic_elements, matrix_element_capacity, "HM2", "resize_transition_matrix_arrays")
            call alloc (lab, matrix_element_capacity, "LAB", "resize_transition_matrix_arrays" )
            call alloc (nptr, matrix_element_capacity, "NPTR", "resize_transition_matrix_arrays" )
        case (2)
            new_capacity = 2*matrix_element_capacity
            call ralloc (cached_first_orbital_indices, new_capacity, "JJA", "resize_transition_matrix_arrays")
            call ralloc (cached_second_orbital_indices, new_capacity, "JJB", "resize_transition_matrix_arrays" )
            call ralloc (cached_forward_babushkin_elements, new_capacity, "HB1", "resize_transition_matrix_arrays")
            call ralloc (cached_reverse_babushkin_elements, new_capacity, "HB2", "resize_transition_matrix_arrays")
            call ralloc (cached_forward_coulomb_elements, new_capacity, "HC1", "resize_transition_matrix_arrays")
            call ralloc (cached_reverse_coulomb_elements, new_capacity, "HC2", "resize_transition_matrix_arrays")
            call ralloc (cached_forward_magnetic_elements, new_capacity, "HM1", "resize_transition_matrix_arrays")
            call ralloc (cached_reverse_magnetic_elements, new_capacity, "HM2", "resize_transition_matrix_arrays")
            call ralloc (lab, new_capacity, "LAB", "resize_transition_matrix_arrays" )
            call ralloc (nptr, new_capacity, "NPTR", "resize_transition_matrix_arrays" )
            matrix_element_capacity = new_capacity
        case (3)
            call dalloc (cached_first_orbital_indices, "JJA", "resize_transition_matrix_arrays")
            call dalloc (cached_second_orbital_indices, "JJB", "resize_transition_matrix_arrays" )
            call dalloc (cached_forward_babushkin_elements, "HB1", "resize_transition_matrix_arrays")
            call dalloc (cached_reverse_babushkin_elements, "HB2", "resize_transition_matrix_arrays")
            call dalloc (cached_forward_coulomb_elements, "HC1", "resize_transition_matrix_arrays")
            call dalloc (cached_reverse_coulomb_elements, "HC2", "resize_transition_matrix_arrays")
            call dalloc (cached_forward_magnetic_elements, "HM1", "resize_transition_matrix_arrays")
            call dalloc (cached_reverse_magnetic_elements, "HM2", "resize_transition_matrix_arrays")
            call dalloc (lab, "LAB", "resize_transition_matrix_arrays" )
            call dalloc (nptr, "NPTR", "resize_transition_matrix_arrays" )
        case default
            write (output_unit, *) "resize_transition_matrix_arrays: Invalid resize_mode = ", resize_mode
            stop
        end select
        return
    end subroutine resize_transition_matrix_arrays
end module resize_transition_matrix_arrays_interface
