module write_mcp_sparsity_interface
    implicit none (type, external)

    ! Module interface
    private
    public :: write_mcp_sparsity
contains

    !  This routine examines lists
    !                              (IC,IR,npos)
    !  to set up the array  IENDC  required by the Davidson eigensolver
    !  of Stathopoulos and Fischer.
    !
    ! Written by Farid A. Parpia. Last revision: 10 Dec 1992
    !  Modified for block interactions by C. F. Fischer        May 1997
    !  Modified for multi-processors   by Xinghong He       03 Jul 1998
    !
    ! Currently shared by mcpblk, mcpmpi
    subroutine write_mcp_sparsity(write_sparsity_summary,nonzero_element_count,print_details,symmetry_block_index,mpi_rank, &
        & mpi_process_count,output_file_prefix)
        ! Module dependencies
        use mcp_generation_options, only: mcp_temporary_units
        use, intrinsic :: iso_fortran_env, only: output_unit
        use array_memory_management, only: alloc, dalloc
        use orbital_csf_basis, only: csf_count
        use standard_io_units, only: stderr_unit

        ! Procedure interfaces
        use write_mcp_sparsity_summary_interface, only: write_mcp_sparsity_summary
        implicit none (type, external)

        ! Arguments and local declarations
        integer :: mcp_append_unit
        procedure(write_mcp_sparsity_summary) :: write_sparsity_summary
        integer, intent(in) :: nonzero_element_count
        integer, intent(in) :: symmetry_block_index
        integer, intent(in) :: mpi_rank
        integer, intent(in) :: mpi_process_count
        logical  :: print_details
        character, intent(in) :: output_file_prefix*(*)
        integer :: stored_symmetry_block_index, previous_column_end, previous_column_index, sparse_entry_index, &
            & column_index, cumulative_nonzero_count, &
            & io_status, csf_column_index
        integer, pointer :: column_end_positions(:)
        integer, pointer :: row_indices(:)
        character :: mcp_record_signature*3

        if (mpi_rank == 0) write (output_unit, *) &
            "Analysing sparse matrix array definition file ...", 30

        read (mcp_temporary_units(30)) mcp_record_signature, stored_symmetry_block_index
        if (symmetry_block_index /= stored_symmetry_block_index) then
            write (stderr_unit, *) "write_mcp_sparsity: nb = ", symmetry_block_index, ".NE. mb (=", stored_symmetry_block_index, ")"
            stop
        end if
        ! Allocate storage for IENDC(0:NCF)
        call alloc (column_end_positions, 0,  csf_count,"column_end_positions","write_mcp_sparsity"  )
        if (nonzero_element_count < size(column_end_positions(mpi_rank+1::mpi_process_count))) &
            error stop "write_mcp_sparsity: missing diagonal entries"
        call alloc (row_indices, nonzero_element_count, "row_indices", "write_mcp_sparsity" )
        !   Analyse data on file 30; set up IENDC and IROW
        ! In multiprocessor environment, iendc of each node will have the
        ! same length (ncf+1); but will have its own part filled. irow is
        ! local, and its length is determined by the local parameter nnonz.

        column_end_positions = 0
        previous_column_end = 0
        previous_column_index = 0
        do sparse_entry_index = 1, nonzero_element_count
            read (mcp_temporary_units(30)) column_index, row_indices(sparse_entry_index), cumulative_nonzero_count
            if (column_index /= previous_column_index) then
                column_end_positions(previous_column_index) = previous_column_end
                previous_column_index = column_index
            end if
            previous_column_end = cumulative_nonzero_count
        end do
        ! xhh - changed to suits MPI environment as well
        !       IENDC(NCF) = IEND
        column_end_positions(previous_column_index) = previous_column_end
        ! Sorting complete; rewrite to mcpXXX.30 file
        open(newunit=mcp_append_unit, file=output_file_prefix//".30", status="OLD", form="UNFORMATTED", iostat=io_status&
            , position="APPEND")
        if (io_status /= 0) then
            write (stderr_unit, *) " Error when opening ", output_file_prefix//".30"
            stop
        end if

        write (mcp_append_unit) "MCP", symmetry_block_index, csf_count
        write (mcp_append_unit) nonzero_element_count
        write (mcp_append_unit) (column_end_positions(csf_column_index),csf_column_index=mpi_rank + 1,csf_count, &
            & mpi_process_count), &
            & (row_indices(sparse_entry_index),sparse_entry_index=1,nonzero_element_count)
        close(mcp_append_unit)
        !    Deallocate storage
        call dalloc (column_end_positions, "column_end_positions", "write_mcp_sparsity")
        call dalloc (row_indices, "row_indices", "write_mcp_sparsity")
        call write_sparsity_summary (print_details, nonzero_element_count, csf_count)
        return
    end subroutine write_mcp_sparsity
end module write_mcp_sparsity_interface
