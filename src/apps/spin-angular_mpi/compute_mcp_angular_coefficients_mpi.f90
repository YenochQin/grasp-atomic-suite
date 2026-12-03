! Generate this rank's angular contributions to one spin-angular symmetry block.
module compute_mcp_angular_coefficients_mpi_interface
    implicit none (type, external)

    ! Module interface
    private
    public :: compute_spin_angular_coefficients_mpi
contains

    ! This routine controls the computation  and storage of the values
    ! and all indices of the angular coefficients
    !
    !                                     k
    !                 T  (ab)            V  (abcd)
    ! rs
    !
    ! k is the multipolarity of a two-particle Coulomb integral. a, b,
    ! c and d are orbital sequence numbers.  r and s are configuration
    ! state function indices.
    !
    ! Written by Farid A. Parpia. Last revision: 28 Sep 1993
    ! Modified by C. Froese Fischer for block computation.
    ! Modified by G. Gaigalas and J. Bieron for new spin-angular
    ! integration                                        01 April 2012
    subroutine compute_spin_angular_coefficients_mpi (symmetry_block_index, is_restart, indexed_output, lbl_prefix)
        ! Module dependencies
        use mpi_indexed_mcp, only: indexed_mcp
        use mpi_io_errors, only: fail_input_io_mpi
        use lbl_angular_reuse, only: prefix_record, lbl_prefix_block, read_lbl_column
        use mcp_generation_options, only: mcp_temporary_units, angular_coefficient_cutoff
        use calculation_file_units, only: summary_output_unit
        use debug_output_settings, only: angular_debug_unit, ensure_debug_output
        use, intrinsic :: iso_fortran_env, only: real64
        use iso_fortran_env, only: int64
        use rangular_profile, only: stage_clock, record_stage
        use grasp_parameters,   only:  max_orbitals, orbital_index_radix
        use array_memory_management, only: alloc, dalloc
        use mpi_state,           only:  mpi_rank, mpi_process_count

        ! Procedure interfaces
        use write_mcp_sparsity_summary_mpi_interface, only: write_mcp_sparsity_summary_mpi
        use locate_mcp_restart_position_interface, only: locate_mcp_restart_position

        ! Module dependencies
        use angular_coefficient_buffer, only: manage_angular_coefficient_buffer
        use two_electron_angular_coefficients, only: calculate_two_electron_angular_coefficients

        ! Procedure interfaces
        use write_mcp_sparsity_interface, only: write_mcp_sparsity
        use sort_mcp_coefficients_interface, only: sort_mcp_coefficients

        ! Module dependencies
        use angular_coefficient_buffer_state,  only: angular_coefficient_count, angular_coefficient_labels, angular_coefficients
        use debug_output_settings,   only: ldbpa
        use calculation_input_defaults, only: nondefault_options_flag
        use csf_block_cutoffs,    only: active_csf_cutoffs
        use mcp_generation_options,     only: max_coulomb_multipole_rank, diagonal_only, use_first_order_restriction
        use orbital_csf_basis,     only: csf_count, csf_subshell_occupations
        use csf_coupling_data,    only: csf_subshell_quantum_codes, csf_angular_codes
        use one_electron_scalar_coefficients, only: calculate_one_electron_scalar_coefficients
        use closed_shell_mcp, only: calculate_closed_shell_mcp
        implicit none (type, external)

        ! Arguments
        type(lbl_prefix_block), intent(inout) :: lbl_prefix
        integer  :: symmetry_block_index

        logical , intent(in) :: is_restart
        type(indexed_mcp), intent(inout) :: indexed_output

        type(prefix_record), allocatable :: retained_column_records(:)
        integer :: retained_record_index

        ! Local constants
        integer, parameter :: orbital_index_radix_squared = orbital_index_radix*orbital_index_radix


        ! Local declarations
        integer, pointer :: two_electron_counts_by_rank(:)
        integer :: first_bra_csf_column_index,first_ket_csf_row_index, matrix_element_position, one_electron_coefficient_count, &
            multipole_rank, bra_csf_column_index, ket_csf_row_index, orbital_a, &
            & orbital_b,packed_orbital_label,angular_coefficient_index,orbital_c, &
            orbital_d, orbital_swap_count, orbital_swap_temporary, first_orbital_pair_label, second_orbital_pair_label, &
                & distinct_radial_integral_count
        real(real64) :: one_electron_shell_coefficients(max_orbitals)
        real(real64) :: two_electron_angular_coefficient
        logical :: is_direct_monopole_integral, increment_matrix_position
        integer(int64) :: stage_start_count, packed_orbital_label_wide
        !    Allocate storage to the array that stores the lengths
        !    of the lists of V coefficients of each multipolarity
        stage_start_count = stage_clock()
        call alloc(two_electron_counts_by_rank, 0, max_coulomb_multipole_rank, "two_electron_counts_by_rank", &
            "compute_spin_angular_coefficients_mpi")
        ! If this is a restart, determine the pair of CSFs with which
        ! the computation should begin.
        ! If not restart, initialize the counters for the total number of
        ! T coefficients and V coefficients of each multipolarity.
        if (is_restart) then
            print *, "Not ready for RESTART"
            stop
            call locate_mcp_restart_position (first_bra_csf_column_index, first_ket_csf_row_index, matrix_element_position, &
                & one_electron_coefficient_count, two_electron_counts_by_rank)
        else
            first_bra_csf_column_index = 1 + mpi_rank
            matrix_element_position = 0
            one_electron_coefficient_count = 0
            do multipole_rank = 0, max_coulomb_multipole_rank
                two_electron_counts_by_rank(multipole_rank) = 0
            end do
        end if
        ! Allocate storage for the arrays in BUFFER
        call manage_angular_coefficient_buffer (1)
        ! Write header to  .dbg  file if appropriate
        if (ldbpa(2) .or. ldbpa(3)) then
            call ensure_debug_output()
            write (angular_debug_unit,'(/"From compute_spin_angular_coefficients_mpi:")')
        end if
        ! JA and JB respectively refer to the initial and final states
        ! in the list of NCF configurations
        call record_stage("coefficient_buffer_allocation",symmetry_block_index,stage_start_count)
        stage_start_count = stage_clock()
        if (csf_count >= huge(0)-mpi_process_count) &
            call fail_input_io_mpi(0,mcp_temporary_units(30),"spin-angular CSF column loop exceeds integer range")
        do bra_csf_column_index = first_bra_csf_column_index, csf_count, mpi_process_count
            if (allocated(lbl_prefix%offsets)) then
                if (read_lbl_column(lbl_prefix, bra_csf_column_index, retained_column_records)) then
                    do retained_record_index = 1, size(retained_column_records)
                        if (retained_column_records(retained_record_index)%channel == 30) then
                            if (matrix_element_position >= huge(0)-1) error stop "LBL sparse position exceeds integer capacity"
                            matrix_element_position = matrix_element_position + 1
                            write(mcp_temporary_units(30)) bra_csf_column_index, &
                                & retained_column_records(retained_record_index)%row, matrix_element_position
                        else
                            call store_contribution(retained_column_records(retained_record_index)%channel, &
                                & retained_column_records(retained_record_index)%label, &
                                & retained_column_records(retained_record_index)%coefficient)
                        end if
                    end do
                    cycle
                end if
            end if
            first_ket_csf_row_index = 1
            do ket_csf_row_index = first_ket_csf_row_index, bra_csf_column_index
                if (diagonal_only .or. (use_first_order_restriction .and. &
                    & (ket_csf_row_index > active_csf_cutoffs(symmetry_block_index))) ) then
                    if (ket_csf_row_index /= bra_csf_column_index) cycle
                end if
                if (lbl_prefix%report_visits) lbl_prefix%generated_pairs = lbl_prefix%generated_pairs + 1
                ! LINCR is .TRUE. if npos is to be incremented by 1; there
                ! is always a diagonal element in each column
                if (ket_csf_row_index /= bra_csf_column_index) then
                    increment_matrix_position = .true.
                else
                    call increment_count(matrix_element_position,30)
                    increment_matrix_position = .false.
                end if
                if (ket_csf_row_index /= bra_csf_column_index) then
                    ! Compute T coefficients
                    call calculate_one_electron_scalar_coefficients(bra_csf_column_index,ket_csf_row_index,orbital_a,orbital_b, &
                        & one_electron_shell_coefficients)
                    if (orbital_a /= 0 .and. orbital_a /= orbital_b .and.       &
                        abs (one_electron_shell_coefficients(1)) > angular_coefficient_cutoff) then
                        call increment_count(matrix_element_position,30)
                        increment_matrix_position = .false.
                        packed_orbital_label = min (orbital_a,orbital_b) * orbital_index_radix + max &
                            & (orbital_a, &
                            & orbital_b)
                        call store_contribution(31, packed_orbital_label, one_electron_shell_coefficients(1))
                    end if
                end if
                ! Call the MCP package to generate V coefficients; ac and bd
                ! are the density pairs. NVCOEF is initialized here but changed
                ! in /rkco/cor[d] via COMMON.
                angular_coefficient_count = 0
                call calculate_two_electron_angular_coefficients (bra_csf_column_index, ket_csf_row_index, &
                    & calculate_closed_shell_mcp, 0, 1)
                do angular_coefficient_index = 1, angular_coefficient_count
                    two_electron_angular_coefficient = angular_coefficients(angular_coefficient_index)
                    if (abs (two_electron_angular_coefficient) > angular_coefficient_cutoff) then
                        orbital_a = angular_coefficient_labels(1,angular_coefficient_index)
                        orbital_b = angular_coefficient_labels(2,angular_coefficient_index)
                        orbital_c = angular_coefficient_labels(3,angular_coefficient_index)
                        orbital_d = angular_coefficient_labels(4,angular_coefficient_index)
                        multipole_rank  = angular_coefficient_labels(5,angular_coefficient_index)
                        is_direct_monopole_integral=(multipole_rank==0).and.(orbital_a==orbital_c).and.(orbital_b==orbital_d)
                        if (.not. is_direct_monopole_integral) then
                            ! Swap index to make sure IA <= IC, IB <= ID and record the number
                            ! of swaps
                            orbital_swap_count = 0
                            if (orbital_a > orbital_c) then
                                orbital_swap_temporary = orbital_c
                                orbital_c = orbital_a
                                orbital_a = orbital_swap_temporary
                                orbital_swap_count = orbital_swap_count + 1
                            end if
                            if (orbital_b > orbital_d) then
                                orbital_swap_temporary = orbital_d
                                orbital_d = orbital_b
                                orbital_b = orbital_swap_temporary
                                orbital_swap_count = orbital_swap_count + 1
                            end if
                            if (increment_matrix_position) then
                                call increment_count(matrix_element_position,30)
                                increment_matrix_position = .false.
                            end if
                            if (multipole_rank < 0 .or. multipole_rank > max_coulomb_multipole_rank) &
                                call fail_input_io_mpi(0,mcp_temporary_units(30),"spin-angular multipole channel out of range")
                            first_orbital_pair_label = orbital_a * orbital_index_radix + orbital_c
                            second_orbital_pair_label = orbital_b * orbital_index_radix + orbital_d
                            packed_orbital_label_wide = int(min(first_orbital_pair_label,second_orbital_pair_label),int64) * &
                                orbital_index_radix_squared + max(first_orbital_pair_label,second_orbital_pair_label)
                            if (packed_orbital_label_wide <= 0 .or. packed_orbital_label_wide > huge(packed_orbital_label)) &
                                call fail_input_io_mpi(0,mcp_temporary_units(32+multipole_rank), &
                                    "spin-angular orbital label exceeds integer range")
                            packed_orbital_label = int(packed_orbital_label_wide)
                            call store_contribution(32+multipole_rank, packed_orbital_label, two_electron_angular_coefficient)
                        end if
                    end if
                end do
                ! All angular coefficients for this pair of CSFs have been
                ! generated; update file 30
                if ((ket_csf_row_index == bra_csf_column_index) .or. (.not. increment_matrix_position))   &
                    write (mcp_temporary_units(30)) bra_csf_column_index, ket_csf_row_index, matrix_element_position
            end do
            if (mod(bra_csf_column_index-1,100) == 0) print "(A4,I7,A9,I10,A9,I3,A8,I3)",  &
                "Row ",bra_csf_column_index," nnonz = ",matrix_element_position," block = ",symmetry_block_index," myid = ",mpi_rank
        end do
        call record_stage("pair_generation_and_buffering",symmetry_block_index,stage_start_count, &
            int(one_electron_coefficient_count,int64)+sum(int(two_electron_counts_by_rank,int64)),storage="disk")
        stage_start_count = stage_clock()
        ! Deallocate storage that is no longer required
        deallocate(csf_subshell_occupations)
        deallocate(csf_subshell_quantum_codes)
        deallocate(csf_angular_codes)
        call manage_angular_coefficient_buffer (3)
        call record_stage("csf_and_pair_buffer_release",symmetry_block_index,stage_start_count)
        ! Write out a report for this run
        if (nondefault_options_flag /= 0 .and. mpi_rank == 0) then
            write (summary_output_unit,*)
            write (summary_output_unit,*) one_electron_coefficient_count, " T coefficients generated;"
            do multipole_rank = 0, max_coulomb_multipole_rank
                write (summary_output_unit,*) two_electron_counts_by_rank(multipole_rank)," V(k=",multipole_rank, &
                    & ") coefficients generated;"
            end do
        end if
        ! Set up sparse structure definition arrays in file 30

        stage_start_count = stage_clock()
        rewind (mcp_temporary_units(30))
        call write_mcp_sparsity (write_mcp_sparsity_summary_mpi, matrix_element_position, ldbpa(4), &
            & symmetry_block_index, mpi_rank, &
            & mpi_process_count, indexed_output)
        close (mcp_temporary_units(30), status = "DELETE")
        call record_stage("sparse_structure_and_output",symmetry_block_index,stage_start_count, &
            & int(matrix_element_position,int64),storage="disk")
        ! Sort spin-angular coefficients into integral-based lists
        !
        ! 1) the T coefficient
        stage_start_count = stage_clock()
        rewind (mcp_temporary_units(31))
        call sort_mcp_coefficients (31, (one_electron_coefficient_count), distinct_radial_integral_count, ldbpa(2), &
            & symmetry_block_index, &
            indexed_output)
        if (nondefault_options_flag /= 0 .and. mpi_rank == 0) then
            write (summary_output_unit,*) distinct_radial_integral_count, " I(ab) integrals;"
        end if
        close (mcp_temporary_units(31), status = "DELETE")
        call record_stage("sort_and_output",symmetry_block_index,stage_start_count,int(one_electron_coefficient_count, &
            & int64),31,"disk")
        ! 2) the V coefficient
        do multipole_rank = 0, max_coulomb_multipole_rank
            stage_start_count = stage_clock()
            rewind (mcp_temporary_units(multipole_rank+32))
            call sort_mcp_coefficients (multipole_rank+32, (two_electron_counts_by_rank(multipole_rank)), &
                & distinct_radial_integral_count, ldbpa(3), symmetry_block_index, &
                indexed_output)
            if (nondefault_options_flag /= 0 .and. mpi_rank == 0) then
                write (summary_output_unit,*) " k = ", multipole_rank, ": ", distinct_radial_integral_count, " Slater integrals;"
            end if
            close (mcp_temporary_units(multipole_rank+32), status = "DELETE")
            call record_stage("sort_and_output",symmetry_block_index,stage_start_count, &
                & int(two_electron_counts_by_rank(multipole_rank),int64),multipole_rank+32,"disk")
        end do
        call dalloc(two_electron_counts_by_rank, "two_electron_counts_by_rank", "compute_spin_angular_coefficients_mpi")
    contains

        subroutine store_contribution(mcp_channel_index, packed_integral_label, angular_coefficient)
            integer, intent(in) :: mcp_channel_index, packed_integral_label
            real(real64), intent(in) :: angular_coefficient
            if (mcp_channel_index == 31) then
                call increment_count(one_electron_coefficient_count, mcp_channel_index)
            else
                call increment_count(two_electron_counts_by_rank(mcp_channel_index-32), mcp_channel_index)
            end if
            write(mcp_temporary_units(mcp_channel_index)) bra_csf_column_index, matrix_element_position, &
                & packed_integral_label, angular_coefficient
        end subroutine

        subroutine increment_count(rank_local_count, mcp_channel_index)
            integer, intent(inout) :: rank_local_count
            integer, intent(in) :: mcp_channel_index
            ! The temporary records and the in-memory sort use default integers.
            if (rank_local_count >= huge(rank_local_count)-1) &
                call fail_input_io_mpi(0,mcp_temporary_units(mcp_channel_index), &
                "spin-angular rank-local position or channel count exceeds integer range")
            rank_local_count = rank_local_count + 1
        end subroutine increment_count
    end subroutine compute_spin_angular_coefficients_mpi
end module compute_mcp_angular_coefficients_mpi_interface
