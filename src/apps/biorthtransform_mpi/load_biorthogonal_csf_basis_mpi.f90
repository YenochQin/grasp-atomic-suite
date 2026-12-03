! Load and broadcast the descriptor basis used for one biorthogonal state.
module load_biorthogonal_csf_basis_mpi_interface
    implicit none (type, external)

    ! Module interface
    private
    public :: load_biorthogonal_csf_basis_mpi
contains

    subroutine load_biorthogonal_csf_basis_mpi(state_name,core_subshell_count,basis_load_stage)
        ! Module dependencies
        use mpi_csf_basis_input, only: load_csf_basis_mpi
        use orbital_csf_basis, only: csf_subshell_occupations
        use csf_coupling_data, only: csf_subshell_quantum_codes, csf_angular_codes
        implicit none (type, external)

        ! Arguments
        character(*), intent(in) :: state_name
        integer :: core_subshell_count, basis_load_stage

        ! Local declarations
        integer :: descriptor_load_status
        if (basis_load_stage /= 1) then
            if (allocated(csf_subshell_occupations)) deallocate(csf_subshell_occupations)
            if (allocated(csf_subshell_quantum_codes)) deallocate(csf_subshell_quantum_codes)
            if (allocated(csf_angular_codes)) deallocate(csf_angular_codes)
        end if
        call load_csf_basis_mpi(trim(state_name),core_subshell_count)
        descriptor_load_status=0
        if (descriptor_load_status /= 0) error stop "Biotransform descriptor load failed"
    end subroutine load_biorthogonal_csf_basis_mpi
end module load_biorthogonal_csf_basis_mpi_interface
