! Print selected CI eigenvectors in groups of up to eight columns.
subroutine write_ci_eigenvectors
    ! Module dependencies
    use calculation_file_units, only: summary_output_unit
    use array_memory_management, only: alloc, dalloc
    use eigenstate_expansions, only: csf_mixing_coefficients
    use orbital_csf_basis, only: csf_count
    use selected_level_indices, only: active_level_indices, active_level_count
    implicit none (type, external)

    ! Local declarations
    integer :: active_level_position, first_printed_level_position, last_printed_level_position, printed_level_count, &
        levels_per_print_block, printed_level_position, csf_index
    integer, pointer :: printed_level_indices(:)
    ! Header
    write (summary_output_unit,'(//" Eigenvectors:"/)')
    ! Determine which eigenvectors are to be printed out
    printed_level_count = active_level_count
    call alloc (printed_level_indices,active_level_count,"ILOC", "write_ci_eigenvectors")
    do active_level_position = 1,active_level_count
        printed_level_indices(active_level_position) = active_level_indices(active_level_position)
    end do
    ! There are eight columns across the width of a page
    levels_per_print_block = 8
    ! Set up for the first set of columns
    first_printed_level_position = 1
    last_printed_level_position = levels_per_print_block
    ! Loop over sets of columns
    do
        if (last_printed_level_position > printed_level_count) last_printed_level_position = printed_level_count
        ! Write out the column numbers; skip a line
        write (summary_output_unit,'(1x,8(i8,7x))') (printed_level_indices(printed_level_position),printed_level_position = &
            first_printed_level_position,last_printed_level_position)
        write (summary_output_unit,'(1x)')
        ! Write out the rows
        do csf_index = 1,csf_count
            write (summary_output_unit,'(1x,1p,8d15.7)') (csf_mixing_coefficients(csf_index+(printed_level_position-1)* &
                csf_count),printed_level_position = first_printed_level_position,last_printed_level_position)
            ! Skip a line after every tenth row
            if (mod(csf_index,10) == 0) write (summary_output_unit,'(1x)')
        end do
        ! Set up for the next set of columns
        write (summary_output_unit,'(1x,1p,8d15.7)')
        if (last_printed_level_position >= printed_level_count) exit
        first_printed_level_position = first_printed_level_position+levels_per_print_block
        last_printed_level_position = last_printed_level_position+levels_per_print_block
    end do
    call dalloc (printed_level_indices, "ILOC", "write_ci_eigenvectors")
    return

end subroutine write_ci_eigenvectors
