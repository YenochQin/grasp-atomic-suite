! Open the spin-angular channels and handle the symmetry-block metadata used by the calculation.
module connect_mcp_files_interface
    implicit none (type, external)

    ! Module interface
    private
    public :: connect_mcp_files
contains

    ! Open and check the  .mcp  files. File 30 stores the structure of
    ! H(DC) ; file 31 stores the  T  coefficients;  files 32, 33, ...,
    ! store V(0), V(1), ... .
    !
    ! Written by Farid A. Parpia. Last revision: 08 Dec 1992
    ! MPI version by Xinghong He. Last revision: 30 Jun 1998
    !
    ! Used by mcpvu, mcpmpivu
    subroutine connect_mcp_files(mpi_rank, mpi_process_count, core_subshell_count, block_labels, filehead)
        ! Module dependencies
        use mcp_generation_options, only: mcp_output_units, mcp_temporary_units
        use mcp_generation_options, only: max_coulomb_multipole_rank
        use orbital_csf_basis, only: orbital_count, orbital_two_j
        use hamiltonian_symmetry_blocks, only: csf_counts_by_block, symmetry_block_count
        use standard_io_units, only: stderr_unit
        use integer_format, only: format_integer
        use serial_mcp_header, only: write_serial_mcp_header
        implicit none (type, external)

        ! Arguments
        integer, intent(in) :: mpi_rank
        integer, intent(in) :: mpi_process_count
        integer, intent(in) :: core_subshell_count
        character, intent(in) :: filehead*(*)
        character, intent(in) :: block_labels(*)*8

        ! Local declarations
        integer :: k, lng, text_length, open_status, i
        character :: number_text*2
        ! The maximum multipole rank determines the number of two-electron channels.

        max_coulomb_multipole_rank = 0
        do k = 1, orbital_count
            max_coulomb_multipole_rank = max(max_coulomb_multipole_rank,orbital_two_j(k))
        end do

        ! Replace the active sequential coefficient channels.

        allocate(mcp_output_units(30:32 + max_coulomb_multipole_rank))
        allocate(mcp_temporary_units(30:32 + max_coulomb_multipole_rank))
        lng = len_trim(filehead)
        do k = 30, 32 + max_coulomb_multipole_rank
            call format_integer (k, number_text, text_length)
            open(newunit=mcp_output_units(k), file=filehead(1:lng)//"."//number_text(1:2), form="unformatted", &
                status="replace", iostat=open_status)
            if (open_status == 0) cycle
            do i = 30, k - 1
                close(mcp_output_units(i))
            end do
            write (stderr_unit, *) "Cannot write ", filehead(1:lng)//"."//number_text(1:2), ", iostat=", open_status
            error stop 1
        end do
        ! The structure channel tells the solver which coefficient channels to open.
        write (mcp_output_units(30)) core_subshell_count, symmetry_block_count, max_coulomb_multipole_rank
        write (mcp_output_units(30)) (csf_counts_by_block(i),i=1,symmetry_block_count)
        write (mcp_output_units(30)) (block_labels(i),i=1,symmetry_block_count)

        do k = 30, 32 + max_coulomb_multipole_rank
            call write_serial_mcp_header(mcp_output_units(k), k, symmetry_block_count, mpi_rank, mpi_process_count)
        end do

        return
    end subroutine connect_mcp_files
end module connect_mcp_files_interface
