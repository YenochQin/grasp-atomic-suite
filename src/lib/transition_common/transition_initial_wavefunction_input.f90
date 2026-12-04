module transition_initial_wavefunction_input
    implicit none (type, external)

    ! Module interface
    private
    public :: read_initial_radial_wavefunctions
contains

    ! Load initial-state RAD--WFN records by (n, kappa). Copy the P and Q samples in file order.
    subroutine read_initial_radial_wavefunctions(orbital_path, report_progress)
        ! Module dependencies
        use radial_wavefunction_format, only: wavefunction_layout, read_wavefunction_header, read_orbital_metadata, &
            open_wavefunction_input, read_orbital_payload
        use, intrinsic :: iso_fortran_env, only: output_unit
        use, intrinsic :: iso_fortran_env, only: real64
        use grasp_parameters,   only: max_radial_points
        use atomic_calculation_state, only: max_radial_points, nuclear_charge, speed_of_light_au
        use nuclear_model_parameters_state, only: nuclear_model_parameter_count
        use biorthogonal_orbital_sets, only: initial_orbital_symmetry_labels, initial_orbital_energy_parameters, &
            initial_orbital_origin_exponents, initial_orbital_count, initial_orbital_principal_n, initial_orbital_kappa
        use radial_wavefunctions, only: initial_orbital_last_grid_index, initial_orbital_origin_parameters, &
            initial_radial_large_components, initial_radial_small_components
        implicit none (type, external)
        integer :: storage_status

        ! Arguments and local declarations
        integer :: wavefunction_input_unit
        character(*), intent(in) :: orbital_path
        logical, intent(in) :: report_progress
        integer :: orbital_index, absolute_kappa, loaded_orbital_count, io_status, stored_principal_n, stored_kappa, &
            stored_radial_point_count, radial_index
        real(real64) :: squared_nuclear_coupling, squared_kappa, stored_orbital_energy, stored_origin_parameter
        real(real64), pointer :: stored_large_component(:), stored_small_component(:), stored_radial_grid(:)
        type(wavefunction_layout) :: layout
        if (report_progress) write (output_unit, *) "Loading Radial WaveFunction File for initial state..."
        call open_wavefunction_input(wavefunction_input_unit, orbital_path, io_status)
        if (io_status /= 0) error stop "Cannot open radial wavefunction: "//trim(orbital_path)
        allocate(initial_radial_large_components(max_radial_points, initial_orbital_count), stat=storage_status)
        if (storage_status /= 0) error stop "read_initial_radial_wavefunctions: cannot allocate initial_radial_large_components"
        allocate(initial_radial_small_components(max_radial_points, initial_orbital_count), stat=storage_status)
        if (storage_status /= 0) error stop "read_initial_radial_wavefunctions: cannot allocate initial_radial_small_components"
        ! Use |kappa| for the finite-nucleus origin exponent and sqrt(kappa**2 - (Z/c)**2) for a point nucleus.
        squared_nuclear_coupling = nuclear_charge/speed_of_light_au
        squared_nuclear_coupling = squared_nuclear_coupling*squared_nuclear_coupling
        if (report_progress) write (output_unit, *) "NWII", initial_orbital_count
        do orbital_index = 1, initial_orbital_count
            if (report_progress) write (output_unit, *) &
                initial_orbital_kappa(orbital_index), initial_orbital_principal_n(orbital_index), &
                    initial_orbital_symmetry_labels(orbital_index)
            initial_radial_large_components(:max_radial_points,orbital_index) = 0.0_real64
            initial_radial_small_components(:max_radial_points,orbital_index) = 0.0_real64
            initial_orbital_energy_parameters(orbital_index) = -1.0_real64
            absolute_kappa = abs(initial_orbital_kappa(orbital_index))
            if (nuclear_model_parameter_count > 0) then
                initial_orbital_origin_exponents(orbital_index) = dble(absolute_kappa)
            else if (nuclear_model_parameter_count == 0) then
                squared_kappa = dble(absolute_kappa*absolute_kappa)
                if (squared_kappa >= squared_nuclear_coupling) then
                    initial_orbital_origin_exponents(orbital_index) = sqrt(squared_kappa - squared_nuclear_coupling)
                else
                    write (output_unit, *) "read_initial_radial_wavefunctions: Imaginary gamma parameter"
                    write (output_unit, *) " for ", initial_orbital_principal_n(orbital_index), &
                        initial_orbital_symmetry_labels(orbital_index), &
                        " orbital; the"
                    write (output_unit, *) " point model for the nucleus"
                    write (output_unit, *) " is inappropriate for Z > ", speed_of_light_au, "."
                    stop
                end if
            end if
        end do
        loaded_orbital_count = 0
        call read_wavefunction_header(wavefunction_input_unit, layout, io_status)
        if (io_status /= 0) error stop "Invalid radial wavefunction header"

        do
            call read_orbital_metadata(layout, stored_principal_n, stored_kappa, stored_orbital_energy, &
                stored_radial_point_count, io_status)
            if (is_iostat_end(io_status)) exit
            if (io_status /= 0) error stop "Invalid orbital metadata"
            allocate(stored_large_component(stored_radial_point_count), stat=storage_status)
            if (storage_status /= 0) error stop "read_initial_radial_wavefunctions: cannot allocate stored_large_component"
            allocate(stored_small_component(stored_radial_point_count), stat=storage_status)
            if (storage_status /= 0) error stop "read_initial_radial_wavefunctions: cannot allocate stored_small_component"
            allocate(stored_radial_grid(stored_radial_point_count), stat=storage_status)
            if (storage_status /= 0) error stop "read_initial_radial_wavefunctions: cannot allocate stored_radial_grid"
            ! Read the full payload. Copy P and Q at their existing indices for integration on the common grid.
            call read_orbital_payload(layout, stored_origin_parameter, stored_large_component, stored_small_component, &
                stored_radial_grid)

            do orbital_index = 1, initial_orbital_count
                if (.not.(initial_orbital_energy_parameters(orbital_index)<0.0_real64 .and. &
                    stored_principal_n==initial_orbital_principal_n(orbital_index) .and. &
                    stored_kappa==initial_orbital_kappa(orbital_index)&
                    )) cycle
                initial_orbital_origin_parameters(orbital_index) = stored_origin_parameter
                initial_orbital_energy_parameters(orbital_index) = stored_orbital_energy
                initial_orbital_last_grid_index(orbital_index) = stored_radial_point_count
                do radial_index = 1, initial_orbital_last_grid_index(orbital_index)
                    initial_radial_large_components(radial_index,orbital_index) = stored_large_component(radial_index)
                    initial_radial_small_components(radial_index,orbital_index) = stored_small_component(radial_index)
                end do
                loaded_orbital_count = loaded_orbital_count + 1
            end do
            if (associated(stored_large_component)) then
                deallocate(stored_large_component)
            else
                write(*,'(a)') "read_initial_radial_wavefunctions: stored_large_component is not allocated"
            end if
            if (associated(stored_small_component)) then
                deallocate(stored_small_component)
            else
                write(*,'(a)') "read_initial_radial_wavefunctions: stored_small_component is not allocated"
            end if
            if (associated(stored_radial_grid)) then
                deallocate(stored_radial_grid)
            else
                write(*,'(a)') "read_initial_radial_wavefunctions: stored_radial_grid is not allocated"
            end if
        end do
        ! Incomplete orbital input cannot supply the subsequent mapped radial integrals.
        if (loaded_orbital_count < initial_orbital_count) then
            write (output_unit, *) "read_initial_radial_wavefunctions: All required orbitals not"
            write (output_unit, *) " found."
            stop
        end if
        if (report_progress) write (output_unit, *) " ... load complete;"
        close(wavefunction_input_unit)

        return
    end subroutine read_initial_radial_wavefunctions
end module transition_initial_wavefunction_input
