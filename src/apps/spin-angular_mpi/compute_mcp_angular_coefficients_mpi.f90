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
    subroutine compute_spin_angular_coefficients_mpi (nb, is_restart, indexed_output, lbl_prefix)
        ! Module dependencies
        use mpi_indexed_mcp, only: indexed_mcp
        use mpi_io_errors, only: fail_input_io_mpi
        use lbl_angular_reuse, only: prefix_record, lbl_prefix_block, read_lbl_column
        use mcp_generation_options, only: mcp_temporary_units, cutoff => angular_coefficient_cutoff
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
        integer  :: nb

        logical , intent(in) :: is_restart
        type(indexed_mcp), intent(inout) :: indexed_output

        type(prefix_record), allocatable :: old_column(:)

        ! Local constants
        integer, parameter :: orbital_index_radix_squared = orbital_index_radix*orbital_index_radix


        ! Local declarations
        integer, pointer :: two_electron_counts_by_rank(:)
        integer :: first_bra_csf_index,first_ket_csf_index, matrix_element_position, one_electron_coefficient_count, &
            k, csf_index, ket_csf_index, bra_orbital_index, &
            & ket_orbital_index,packed_orbital_label,i,ic, &
            id, nswap, iswap, first_orbital_pair_label, second_orbital_pair_label, distinct_radial_integral_count
        real(real64) :: shell_coefficients(max_orbitals)
        real(real64) :: vcoeff
        logical :: f0int, lincr
        integer(int64) :: stage_start_count, wide_label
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
            call locate_mcp_restart_position (first_bra_csf_index, first_ket_csf_index, matrix_element_position, &
                & one_electron_coefficient_count, two_electron_counts_by_rank)
        else
            first_bra_csf_index = 1 + mpi_rank
            matrix_element_position = 0
            one_electron_coefficient_count = 0
            do k = 0, max_coulomb_multipole_rank
                two_electron_counts_by_rank(k) = 0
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
        call record_stage("coefficient_buffer_allocation",nb,stage_start_count)
        stage_start_count = stage_clock()
        if (csf_count >= huge(0)-mpi_process_count) &
            call fail_input_io_mpi(0,mcp_temporary_units(30),"spin-angular CSF column loop exceeds integer range")
        do csf_index = first_bra_csf_index, csf_count, mpi_process_count
            if (allocated(lbl_prefix%offsets)) then
                if (read_lbl_column(lbl_prefix, csf_index, old_column)) then
                    do i = 1, size(old_column)
                        if (old_column(i)%channel == 30) then
                            if (matrix_element_position >= huge(0)-1) error stop "LBL sparse position exceeds integer capacity"
                            matrix_element_position = matrix_element_position + 1
                            write(mcp_temporary_units(30)) csf_index, old_column(i)%row, matrix_element_position
                        else
                            call store_contribution(old_column(i)%channel, old_column(i)%label, old_column(i)%coefficient)
                        end if
                    end do
                    cycle
                end if
            end if
            first_ket_csf_index = 1
            do ket_csf_index = first_ket_csf_index, csf_index
                if (diagonal_only .or. (use_first_order_restriction .and. (ket_csf_index > active_csf_cutoffs(nb))) ) then
                    if (ket_csf_index /= csf_index) cycle
                end if
                if (lbl_prefix%report_visits) lbl_prefix%generated_pairs = lbl_prefix%generated_pairs + 1
                ! LINCR is .TRUE. if npos is to be incremented by 1; there
                ! is always a diagonal element in each column
                if (ket_csf_index /= csf_index) then
                    lincr = .true.
                else
                    call increment_count(matrix_element_position,30)
                    lincr = .false.
                end if
                if (ket_csf_index /= csf_index) then
                    ! Compute T coefficients
                    call calculate_one_electron_scalar_coefficients(csf_index,ket_csf_index,bra_orbital_index,ket_orbital_index, &
                        & shell_coefficients)
                    if (bra_orbital_index /= 0 .and. bra_orbital_index /= ket_orbital_index .and.       &
                        abs (shell_coefficients(1)) > cutoff) then
                        call increment_count(matrix_element_position,30)
                        lincr = .false.
                        packed_orbital_label = min (bra_orbital_index,ket_orbital_index) * orbital_index_radix + max &
                            & (bra_orbital_index, &
                            & ket_orbital_index)
                        call store_contribution(31, packed_orbital_label, shell_coefficients(1))
                    end if
                end if
                ! Call the MCP package to generate V coefficients; ac and bd
                ! are the density pairs. NVCOEF is initialized here but changed
                ! in /rkco/cor[d] via COMMON.
                angular_coefficient_count = 0
                call calculate_two_electron_angular_coefficients (csf_index, ket_csf_index, calculate_closed_shell_mcp, 0, 1)
                do i = 1, angular_coefficient_count
                    vcoeff = angular_coefficients(i)
                    if (abs (vcoeff) > cutoff) then
                        bra_orbital_index = angular_coefficient_labels(1,i)
                        ket_orbital_index = angular_coefficient_labels(2,i)
                        ic = angular_coefficient_labels(3,i)
                        id = angular_coefficient_labels(4,i)
                        k  = angular_coefficient_labels(5,i)
                        f0int=(k==0).and.(bra_orbital_index==ic).and.(ket_orbital_index==id)
                        if (.not. f0int) then
                            ! Swap index to make sure IA <= IC, IB <= ID and record the number
                            ! of swaps
                            nswap = 0
                            if (bra_orbital_index > ic) then
                                iswap = ic
                                ic = bra_orbital_index
                                bra_orbital_index = iswap
                                nswap = nswap + 1
                            end if
                            if (ket_orbital_index > id) then
                                iswap = id
                                id = ket_orbital_index
                                ket_orbital_index = iswap
                                nswap = nswap + 1
                            end if
                            if (lincr) then
                                call increment_count(matrix_element_position,30)
                                lincr = .false.
                            end if
                            if (k < 0 .or. k > max_coulomb_multipole_rank) &
                                call fail_input_io_mpi(0,mcp_temporary_units(30),"spin-angular multipole channel out of range")
                            first_orbital_pair_label = bra_orbital_index * orbital_index_radix + ic
                            second_orbital_pair_label = ket_orbital_index * orbital_index_radix + id
                            wide_label = int(min(first_orbital_pair_label,second_orbital_pair_label),int64) * &
                                orbital_index_radix_squared + max(first_orbital_pair_label,second_orbital_pair_label)
                            if (wide_label <= 0 .or. wide_label > huge(packed_orbital_label)) &
                                call fail_input_io_mpi(0,mcp_temporary_units(32+k), &
                                    "spin-angular orbital label exceeds integer range")
                            packed_orbital_label = int(wide_label)
                            call store_contribution(32+k, packed_orbital_label, vcoeff)
                        end if
                    end if
                end do
                ! All angular coefficients for this pair of CSFs have been
                ! generated; update file 30
                if ((ket_csf_index == csf_index) .or. (.not. lincr))   &
                    write (mcp_temporary_units(30)) csf_index, ket_csf_index, matrix_element_position
            end do
            if (mod(csf_index-1,100) == 0) print "(A4,I7,A9,I10,A9,I3,A8,I3)",  &
                "Row ",csf_index," nnonz = ",matrix_element_position," block = ",nb," myid = ",mpi_rank
        end do
        call record_stage("pair_generation_and_buffering",nb,stage_start_count, &
            int(one_electron_coefficient_count,int64)+sum(int(two_electron_counts_by_rank,int64)),storage="disk")
        stage_start_count = stage_clock()
        ! Deallocate storage that is no longer required
        deallocate(csf_subshell_occupations)
        deallocate(csf_subshell_quantum_codes)
        deallocate(csf_angular_codes)
        call manage_angular_coefficient_buffer (3)
        call record_stage("csf_and_pair_buffer_release",nb,stage_start_count)
        ! Write out a report for this run
        if (nondefault_options_flag /= 0 .and. mpi_rank == 0) then
            write (summary_output_unit,*)
            write (summary_output_unit,*) one_electron_coefficient_count, " T coefficients generated;"
            do k = 0, max_coulomb_multipole_rank
                write (summary_output_unit,*) two_electron_counts_by_rank(k)," V(k=",k,") coefficients generated;"
            end do
        end if
        ! Set up sparse structure definition arrays in file 30

        stage_start_count = stage_clock()
        rewind (mcp_temporary_units(30))
        call write_mcp_sparsity (write_mcp_sparsity_summary_mpi, matrix_element_position, ldbpa(4), nb, mpi_rank, &
            & mpi_process_count, indexed_output)
        close (mcp_temporary_units(30), status = "DELETE")
        call record_stage("sparse_structure_and_output",nb,stage_start_count,int(matrix_element_position,int64),storage="disk")
        ! Sort spin-angular coefficients into integral-based lists
        !
        ! 1) the T coefficient
        stage_start_count = stage_clock()
        rewind (mcp_temporary_units(31))
        call sort_mcp_coefficients (31, (one_electron_coefficient_count), distinct_radial_integral_count, ldbpa(2), nb, &
            indexed_output)
        if (nondefault_options_flag /= 0 .and. mpi_rank == 0) then
            write (summary_output_unit,*) distinct_radial_integral_count, " I(ab) integrals;"
        end if
        close (mcp_temporary_units(31), status = "DELETE")
        call record_stage("sort_and_output",nb,stage_start_count,int(one_electron_coefficient_count,int64),31,"disk")
        ! 2) the V coefficient
        do k = 0, max_coulomb_multipole_rank
            stage_start_count = stage_clock()
            rewind (mcp_temporary_units(k+32))
            call sort_mcp_coefficients (k+32, (two_electron_counts_by_rank(k)), distinct_radial_integral_count, ldbpa(3), nb, &
                indexed_output)
            if (nondefault_options_flag /= 0 .and. mpi_rank == 0) then
                write (summary_output_unit,*) " k = ", k, ": ", distinct_radial_integral_count, " Slater integrals;"
            end if
            close (mcp_temporary_units(k+32), status = "DELETE")
            call record_stage("sort_and_output",nb,stage_start_count,int(two_electron_counts_by_rank(k),int64),k+32,"disk")
        end do
        call dalloc(two_electron_counts_by_rank, "two_electron_counts_by_rank", "compute_spin_angular_coefficients_mpi")
    contains

        subroutine store_contribution(channel, label, value)
            integer, intent(in) :: channel, label
            real(real64), intent(in) :: value
            if (channel == 31) then
                call increment_count(one_electron_coefficient_count, channel)
            else
                call increment_count(two_electron_counts_by_rank(channel-32), channel)
            end if
            write(mcp_temporary_units(channel)) csf_index, matrix_element_position, label, value
        end subroutine

        subroutine increment_count(count, channel)
            integer, intent(inout) :: count
            integer, intent(in) :: channel
            ! The temporary records and the in-memory sort use default integers.
            if (count >= huge(count)-1) &
                call fail_input_io_mpi(0,mcp_temporary_units(channel), &
                "spin-angular rank-local position or channel count exceeds integer range")
            count = count + 1
        end subroutine increment_count
    end subroutine compute_spin_angular_coefficients_mpi
end module compute_mcp_angular_coefficients_mpi_interface
