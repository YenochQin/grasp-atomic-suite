! Select which J symmetries to transform for the validated state pair.
module select_biorthogonal_symmetries_interface
    use input_error_handling, only: flush_answer_prompt, separate_answer
    implicit none (type, external)

    ! Module interface
    private
    public :: select_biorthogonal_symmetries
contains

    subroutine select_biorthogonal_symmetries()
        ! Module dependencies
        use mpi_io_errors, only: fail_input_io_mpi
        use, intrinsic :: iso_fortran_env, only: output_unit
        use biorthogonal_transition_selection, only: itjqj1, itjqj2, jqj1, jqj2, ntrans
        use yes_no_input, only: read_yes_no
        use mpi_io_errors, only: terminal_abort => abort_input_mpi
        implicit none (type, external)

        ! Local declarations
        integer :: selected_symmetry_index
        logical :: transform_all_symmetries
        transform_all_symmetries = read_yes_no("Transformation of all J symmetries? (y/n)", abort_handler=terminal_abort)
        if (transform_all_symmetries) then
            ntrans = 0
        else
            ntrans = 1
            write (output_unit, *) " Number of initial state J symmetries to be transformed"
            call flush_answer_prompt()
            read (*, *) jqj1
            call separate_answer()
            if (jqj1 < 0 .or. jqj1 > size(itjqj1)) &
                call fail_input_io_mpi(0, -1, "Invalid number of selected J symmetries")
            write (output_unit, *) " Give the J symmetries in the form 2*J"
            call flush_answer_prompt()
            read (*, *) (itjqj1(selected_symmetry_index),selected_symmetry_index=1,jqj1)
            call separate_answer()
            itjqj1(:jqj1) = itjqj1(:jqj1) + 1
            write (output_unit, *) " Number of final state J symmetries to be transformed"
            call flush_answer_prompt()
            read (*, *) jqj2
            call separate_answer()
            if (jqj2 < 0 .or. jqj2 > size(itjqj2)) &
                call fail_input_io_mpi(0, -1, "Invalid number of selected J symmetries")
            write (output_unit, *) " Give the J symmetries in the form 2*J"
            call flush_answer_prompt()
            read (*, *) (itjqj2(selected_symmetry_index),selected_symmetry_index=1,jqj2)
            call separate_answer()
            itjqj2(:jqj2) = itjqj2(:jqj2) + 1
        end if

        return
    end subroutine select_biorthogonal_symmetries
end module select_biorthogonal_symmetries_interface
