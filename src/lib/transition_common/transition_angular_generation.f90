module transition_angular_generation
    implicit none (type, external)

    ! Module interface
    private
    public :: prepare_angular_coefficients, read_angular_block
contains

    ! Generate and sort the angular records on a cache miss. MPI assigns every
    ! ranks-th bra CSF to a rank and stores its own block headers and cache key.
    ! Spin-angular algorithm updated by Jacek Bieron, March 1994.
    subroutine prepare_angular_coefficients(operator_parity, transition_type_index, name, transition_angular_unit, process_layout)
        ! Module dependencies
        use, intrinsic :: iso_fortran_env, only: output_unit
        use, intrinsic :: iso_fortran_env, only: real64
        use grasp_parameters,   only: orbital_index_radix, max_orbitals
        use array_memory_management, only: alloc, dalloc, ralloc
        use transition_basis_blocks, only: initial_transition_block_count, final_transition_block_count, &
            initial_cumulative_csf_counts, final_cumulative_csf_counts
        use debug_output_settings,         only: ldbpa
        use orbital_csf_basis, only: orbital_count
        use transition_off_diagonal_flags, only: different_j_only
        use transition_matrix_workspace, only: transition_multipole_rank, requested_multipole_codes

        ! Procedure interfaces
        use transition_angular_cache, only: transition_cache_key, open_cache

        ! Module dependencies
        use csf_quantum_queries, only: csf_total_j_code
        use one_electron_tensor_coefficients, only: calculate_one_electron_tensor_coefficients

        ! Procedure interfaces
        use sort_transition_angular_coefficients_interface, only: sort_transition_angular_coefficients
        implicit none (type, external)

        ! Arguments
        integer, intent(out) :: transition_angular_unit, operator_parity
        integer, intent(in) :: transition_type_index
        character(*), intent(in) :: name(2)
        integer, intent(in), optional :: process_layout(2)

        ! Local constants
        real(real64), parameter :: cutoff = 1.0e-10_real64

        ! Local declarations
        integer :: coefficient_scratch_unit
        integer :: initial_block_index, final_block_index, nmct, nlabel, first_initial_csf_index, first_final_csf_index, &
            bra_csf_index, ket_csf_index, ncr, orbital_index, ket_orbital_index, newsiz, i
        integer :: ranks, rank, offset, final_csf_offset
        logical :: unequal_j, cache_exists
        type(transition_cache_key) :: key
        integer, pointer :: label(:)
        real(real64), pointer:: coeff(:)
        real(real64) :: shell_coefficients(max_orbitals)
        ranks = 1
        rank = -1
        if (present(process_layout)) then
            ranks = process_layout(1)
            rank = process_layout(2)
        end if
        transition_multipole_rank = abs(requested_multipole_codes(transition_type_index))
        operator_parity = isign(1,requested_multipole_codes(transition_type_index))
        call open_cache(name, requested_multipole_codes(transition_type_index), ranks, rank, &
            transition_angular_unit, key, cache_exists)
        if (cache_exists) return
        unequal_j = different_j_only(requested_multipole_codes(transition_type_index))
        offset = max(0, rank)
        if (.not. present(process_layout)) then
            write (output_unit, *) "LK,IOPAR,from write_transition_angular_coefficients"
            write (output_unit, *) transition_multipole_rank, operator_parity
        end if
        first_initial_csf_index = 1
        do initial_block_index = 1, initial_transition_block_count
            final_csf_offset = initial_cumulative_csf_counts(initial_transition_block_count)
            first_final_csf_index = final_csf_offset + 1
            do final_block_index = 1, final_transition_block_count
                open(newunit=coefficient_scratch_unit, status="scratch", form="unformatted", action="readwrite")
                nmct = 0
                ! If angular data is not available
                ! Generate MCT coefficients for given rank/parity combination and
                ! store them by CSF on coefficient_scratch_unit
                !
                ! Allocate storage to buffer arrays
                nlabel = 32
                call alloc (label, nlabel, "LABEL", "write_transition_angular_coefficients")
                call alloc (coeff, nlabel, "COEFF", "write_transition_angular_coefficients")

                do bra_csf_index = first_initial_csf_index + offset, initial_cumulative_csf_counts(initial_block_index), ranks
                    do ket_csf_index = first_final_csf_index, final_csf_offset + final_cumulative_csf_counts(final_block_index)
                        ! IR = IC
                        ncr = 0

                        ! In many case one is interested only in M1 and E2 transitions between
                        ! levels with different J values. If this is the case then the do check
                        ! on the J quantum numbers of the CSFs before calling TNSRJJ.
                        if (unequal_j) then
                            if (csf_total_j_code(bra_csf_index) == csf_total_j_code(ket_csf_index)) cycle
                        end if
                        call calculate_one_electron_tensor_coefficients(transition_multipole_rank,operator_parity, &
                            bra_csf_index,ket_csf_index, &
                            & orbital_index,ket_orbital_index, &
                            & shell_coefficients)
                        if (orbital_index /= 0) then
                            if (orbital_index == ket_orbital_index) then
                                do orbital_index = 1, orbital_count
                                    if (abs(shell_coefficients(orbital_index)) <= cutoff) cycle
                                    ncr = ncr + 1
                                    if (ncr > nlabel) then
                                        newsiz = 2*nlabel
                                        call ralloc (label,  newsiz, "LABEL", "write_transition_angular_coefficients")
                                        call ralloc (coeff,  newsiz, "COEFF", "write_transition_angular_coefficients")
                                        nlabel = newsiz
                                    end if
                                    label(ncr) = orbital_index*orbital_index_radix + orbital_index
                                    coeff(ncr) = shell_coefficients(orbital_index)
                                end do
                            else
                                if (abs(shell_coefficients(1)) > cutoff) then
                                    ncr = ncr + 1
                                    if (ncr > nlabel) then
                                        newsiz = 2*nlabel
                                        call ralloc (label,  newsiz, "LABEL", "write_transition_angular_coefficients")
                                        call ralloc (coeff,  newsiz, "COEFF", "write_transition_angular_coefficients")
                                        nlabel = newsiz
                                    end if
                                    label(ncr) = orbital_index*orbital_index_radix + ket_orbital_index
                                    coeff(ncr) = shell_coefficients(1)
                                end if
                            end if
                        end if
                        if (ncr <= 0) cycle
                        write (coefficient_scratch_unit) bra_csf_index - first_initial_csf_index + 1, ket_csf_index - &
                            & first_final_csf_index + 1, ncr
                        write (coefficient_scratch_unit) (label(i),coeff(i),i=1,ncr)
                        nmct = nmct + ncr

                    end do
                end do
                ! Deallocate storage for buffer arrays
                call dalloc (label,  "LABEL", "write_transition_angular_coefficients")
                call dalloc (coeff,  "COEFF", "write_transition_angular_coefficients")
                if (.not. present(process_layout)) write (*, &
                    '(/,/,/,1x,i8," MCT coefficients generated for rank ",i2," and parity ",i2,/,/)') &
                    nmct, transition_multipole_rank, operator_parity
                ! Sort the MCT coefficients by integral labels
                call sort_transition_angular_coefficients(coefficient_scratch_unit, transition_angular_unit, ldbpa(2), &
                    initial_block_index, final_block_index, process_layout=process_layout)
                close(coefficient_scratch_unit)
                first_final_csf_index = final_csf_offset + final_cumulative_csf_counts(final_block_index) + 1
            end do
            first_initial_csf_index = initial_cumulative_csf_counts(initial_block_index) + 1
        end do
        ! Read the data back as required by OSCL conventions
        write (transition_angular_unit) key
        rewind (transition_angular_unit)
    end subroutine prepare_angular_coefficients

    subroutine read_angular_block(transition_angular_unit, distributed)
        ! Module dependencies
        use orbital_csf_basis, only: orbital_count
        use transition_matrix_workspace, only: transition_matrix_capacity, hb1, hb2, hc1, hc2, hm1, hm2, jja, jjb, &
            transition_coefficient_capacity, transition_angular_coefficients, transition_bra_csf_indices, &
            transition_ket_csf_indices, stored_transition_integral_count, transition_integral_count, &
            transition_integral_coefficient_offsets, packed_transition_integral_labels, requested_multipole_count

        ! Procedure interfaces
        use resize_transition_matrix_arrays_interface, only: resize_transition_matrix_arrays
        use resize_transition_integral_arrays_interface, only: resize_transition_integral_arrays
        implicit none (type, external)

        ! Arguments
        integer, intent(in) :: transition_angular_unit
        logical, intent(in) :: distributed

        ! Local declarations
        integer :: m, k, initial_block_index, final_block_index, i, labl, ncsf, j
        integer :: process_layout(2)

        m = 0
        k = 0
        if (distributed) then
            read (transition_angular_unit) initial_block_index, final_block_index, orbital_count, requested_multipole_count, &
                process_layout
        else
            read (transition_angular_unit) initial_block_index, final_block_index, orbital_count, requested_multipole_count
        end if
        read (transition_angular_unit) stored_transition_integral_count
        do i = 1, stored_transition_integral_count
            read (transition_angular_unit) labl, ncsf
            m = m + 1
            ! bieron
            if (m >= transition_matrix_capacity) call resize_transition_matrix_arrays (jja, jjb, hb1, hb2, hc1, &
                hc2, hm1, hm2, packed_transition_integral_labels, transition_integral_coefficient_offsets, &
                    transition_matrix_capacity, 2)
            packed_transition_integral_labels(m) = labl
            ! Read configuration pairs and coefficients for this integral
            do while (ncsf + k > transition_coefficient_capacity)
                call resize_transition_integral_arrays (transition_bra_csf_indices, transition_ket_csf_indices, &
                    transition_angular_coefficients, transition_coefficient_capacity, 2)
            end do
            transition_integral_coefficient_offsets(m) = k
            read (transition_angular_unit) (transition_bra_csf_indices(j + k),transition_ket_csf_indices(j + k), &
                transition_angular_coefficients(j + k),j=1,ncsf)
            k = k + ncsf
        end do

        transition_integral_coefficient_offsets(m+1) = k
        transition_integral_count = m
    end subroutine read_angular_block
end module transition_angular_generation
