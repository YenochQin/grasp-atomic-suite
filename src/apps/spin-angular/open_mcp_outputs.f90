! Open the spin-angular output channels and write their block and orbital metadata.
module open_mcp_outputs_interface
    implicit none (type, external)

    ! Module interface
    private
    public :: open_mcp_outputs
contains

    ! A wrapper for setmcp/getinf. setmcp/getinf are then shared by serial
    ! and MPI programs.
    !
    ! Written by Xinghong He. Last revision: 30 Jun 1998
    subroutine open_mcp_outputs(mpi_rank, mpi_process_count, core_subshell_count, block_labels, output_file_prefix)
        ! Module dependencies
        use mcp_generation_options, only: mcp_output_units
        use csf_block_cutoffs, only: active_csf_cutoffs
        use mcp_generation_options, only: diagonal_only, max_coulomb_multipole_rank, use_first_order_restriction

        ! Procedure interfaces
        use connect_mcp_files_interface, only: connect_mcp_files
        use read_calculation_options_interface, only: read_calculation_options
        implicit none (type, external)

        ! Arguments
        integer, intent(in) :: mpi_rank
        integer  :: mpi_process_count
        integer  :: core_subshell_count
        character  :: output_file_prefix*(*)
        character  :: block_labels(*)*8

        ! Local declarations
        integer :: mcp_channel_index

        call connect_mcp_files (mpi_rank, mpi_process_count, core_subshell_count, block_labels, output_file_prefix)

        ! DIAG, ICCUTblk, LFORDR are set in GETINF

        if (mpi_rank == 0) call read_calculation_options

        do mcp_channel_index = 30, 32 + max_coulomb_multipole_rank
            write (mcp_output_units(mcp_channel_index)) diagonal_only, active_csf_cutoffs(1), use_first_order_restriction
        end do

        do mcp_channel_index = 30, 32 + max_coulomb_multipole_rank
            close(mcp_output_units(mcp_channel_index))
        end do

        return
    end subroutine open_mcp_outputs
end module open_mcp_outputs_interface
