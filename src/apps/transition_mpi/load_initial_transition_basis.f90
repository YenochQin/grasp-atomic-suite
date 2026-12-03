! Load the initial-state descriptor basis and retain its original orbital and block metadata.
module load_initial_transition_basis_interface
    implicit none (type, external)

    ! Module interface
    private
    public :: load_initial_transition_basis
contains

    subroutine load_initial_transition_basis (initial_core_subshell_count,state_path_prefix)
        ! Module dependencies
        use csf_descriptor_reader, only: loaded_csf_basis_id
        use transition_basis_blocks, only: transition_csf_basis_ids
        use grasp_parameters,   only: max_orbitals
        use atomic_calculation_state, only: electron_count, initial_electron_count, left_electron_count
        use biorthogonal_orbital_sets, only: max_orbitals, initial_orbital_symmetry_labels, initial_csf_count, &
            initial_orbital_count, initial_orbital_principal_n, initial_orbital_kappa, initial_orbital_l, initial_orbital_two_j
        use orbital_csf_basis, only: csf_count, csf_subshell_occupations, left_occupations, max_orbitals, left_kappa, &
            left_csf_count, left_orbital_labels, left_principal_n, left_orbital_count, orbital_count, orbital_kappa, &
            orbital_l, orbital_principal_n, orbital_symmetry_labels, orbital_two_j
        use csf_coupling_data, only: csf_angular_codes, csf_subshell_quantum_codes, left_angular_codes, &
            left_subshell_quantum_codes, csf_angular_code_count
        use csf_quantum_queries, only: csf_occupation
        use mpi_csf_collectives, only: require_collective_success
        use mpi_csf_basis_input, only: load_csf_basis_mpi
        use transition_basis_blocks, only: transition_block_count, cumulative_csf_counts, initial_transition_block_count, &
            initial_cumulative_csf_counts
        use file_open, only: open_calculation_file
        implicit none (type, external)

        ! Arguments
        integer :: initial_core_subshell_count
        character(*), intent(in) :: state_path_prefix

        ! Local declarations
        integer :: csf_index, subshell_slot, allocation_status, descriptor_core_subshell_count
        integer :: orbital_index
        ! Load the initial V3 descriptor pair before loading the final state.
        call load_csf_basis_mpi(trim(state_path_prefix),descriptor_core_subshell_count)
        allocation_status=0
        if (allocation_status /= 0) error stop "Transition descriptor load failed"
        if (transition_block_count > size(initial_cumulative_csf_counts)) error stop "Transition block capacity exceeded"
        initial_transition_block_count=transition_block_count
        initial_cumulative_csf_counts=0
        initial_cumulative_csf_counts(:transition_block_count)=cumulative_csf_counts(:transition_block_count)
        ! Keep the closed-core count from the descriptor basis.
        initial_core_subshell_count = descriptor_core_subshell_count
        ! Save the initial CSFs and metadata before the final basis replaces the working arrays.
        left_electron_count = electron_count
        initial_electron_count = electron_count
        left_csf_count = csf_count
        left_orbital_count = orbital_count
        allocate(left_occupations(max_orbitals,csf_count),stat=allocation_status)
        if (allocation_status == 0) allocate(left_subshell_quantum_codes(max_orbitals,3,csf_count),stat=allocation_status)
        if (allocation_status == 0) allocate(left_angular_codes(csf_angular_code_count,csf_count),stat=allocation_status)
        call require_collective_success(allocation_status)
        do csf_index = 1,csf_count
            do subshell_slot = 1,max_orbitals
                left_occupations(subshell_slot,csf_index) = csf_subshell_occupations(subshell_slot,csf_index)
                left_subshell_quantum_codes(subshell_slot,1,csf_index) = csf_subshell_quantum_codes(subshell_slot,1,csf_index)
                left_subshell_quantum_codes(subshell_slot,2,csf_index) = csf_subshell_quantum_codes(subshell_slot,2,csf_index)
                left_subshell_quantum_codes(subshell_slot,3,csf_index) = csf_subshell_quantum_codes(subshell_slot,3,csf_index)
            end do
        end do
        left_angular_codes(:,:) = csf_angular_codes
        initial_orbital_count=orbital_count
        initial_csf_count=csf_count
        do orbital_index = 1,orbital_count
            initial_orbital_symmetry_labels(orbital_index) = orbital_symmetry_labels(orbital_index)
            initial_orbital_principal_n(orbital_index) = orbital_principal_n(orbital_index)
            initial_orbital_kappa(orbital_index) = orbital_kappa(orbital_index)
            initial_orbital_l(orbital_index) = orbital_l(orbital_index)
            initial_orbital_two_j(orbital_index) = orbital_two_j(orbital_index)
            left_principal_n(orbital_index) = orbital_principal_n(orbital_index)
            left_kappa(orbital_index) = orbital_kappa(orbital_index)
            left_orbital_labels(orbital_index) = orbital_symmetry_labels(orbital_index)
        end do
        ! Release the working CSF arrays before loading the final basis.
        deallocate(csf_subshell_occupations)
        deallocate(csf_subshell_quantum_codes)
        deallocate(csf_angular_codes)

        transition_csf_basis_ids(1) = loaded_csf_basis_id
        return
    end subroutine load_initial_transition_basis
end module load_initial_transition_basis_interface
