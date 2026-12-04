module biorthogonal_initial_wavefunction_input
    implicit none (type, external)

    ! Module interface
    private
    public :: read_initial_radial_wavefunctions
contains

    ! Match initial-state RAD--WFN records by (n, kappa), then interpolate into kappa-group order.
    subroutine read_initial_radial_wavefunctions(state_name, global_trace_level)
        ! Module dependencies
        use radial_wavefunction_format, only: wavefunction_layout, read_wavefunction_header, read_orbital_metadata, &
            open_wavefunction_input, read_orbital_payload
        use, intrinsic :: iso_fortran_env, only: output_unit
        use calculation_state_files, only: orbital_input_path
        use debug_output_settings, only: angular_debug_unit, ensure_debug_output
        use, intrinsic :: iso_fortran_env, only: real64
        use grasp_parameters,   only: max_orbitals, max_radial_points
        use biorthogonal_orbital_sets, only: max_orbitals, initial_orbital_symmetry_labels, &
            initial_orbital_energy_parameters, initial_orbital_origin_exponents, initial_orbital_count, &
            initial_orbital_principal_n, initial_orbital_kappa
        use atomic_calculation_state,           only: nuclear_charge, speed_of_light_au
        use debug_output_settings, only: rmcdhf_debug_flags
        use nuclear_model_parameters_state, only: nuclear_model_parameter_count
        use biorthogonal_subshell_layout,         only: kappa_group_count, initial_orbital_counts_by_group, &
            initial_orbitals_by_group
        use radial_wavefunctions,          only: initial_radial_large_components, initial_radial_small_components, &
            initial_orbital_origin_parameters, initial_orbital_last_grid_index

        ! Procedure interfaces
        use interpolate_initial_orbital_interface, only: interpolate_initial_orbital
        implicit none (type, external)
        integer :: storage_status

        ! Arguments and local declarations
        integer :: kappa_group_index, group_orbital_index
        integer :: wavefunction_input_unit
        integer , intent(in) :: global_trace_level
        character(*), intent(in) :: state_name
        integer  :: basis_kappa(max_orbitals), basis_principal_n(max_orbitals)
        integer :: local_trace_level, trace_level, orbital_index, absolute_kappa, loaded_orbital_count, io_status, &
            stored_principal_n, stored_kappa, stored_radial_point_count, preceding_group_orbital_count, basis_orbital_index, &
            group_ordered_orbital_index&
            , trace_grid_index, orbital_load_status
        real(real64) :: basis_origin_exponents(max_orbitals)
        real(real64) :: squared_nuclear_coupling, squared_kappa, stored_orbital_energy, stored_origin_parameter, interpolated_norm
        real(real64), pointer :: stored_large_component(:), stored_small_component(:), stored_radial_grid(:)
        character  :: basis_symmetry_labels(max_orbitals)*2
        type(wavefunction_layout) :: layout
        local_trace_level = 0
        trace_level = max0(local_trace_level,global_trace_level)
        trace_level = 0

        write (output_unit, *) "Loading Radial WaveFunction File for initial state..."
        call open_wavefunction_input(wavefunction_input_unit, orbital_input_path(state_name), io_status)
        if (io_status /= 0) error stop "Cannot open radial wavefunction"
        ! Keep the CSF basis labels while filling the orbitals in group order.
        basis_kappa(:initial_orbital_count) = initial_orbital_kappa(:initial_orbital_count)
        basis_principal_n(:initial_orbital_count) = initial_orbital_principal_n(:initial_orbital_count)
        basis_symmetry_labels(:initial_orbital_count) = initial_orbital_symmetry_labels(:initial_orbital_count)
        allocate(initial_radial_large_components(max_radial_points, initial_orbital_count), stat=storage_status)
        if (storage_status /= 0) error stop "read_initial_radial_wavefunctions: cannot allocate initial_radial_large_components"
        allocate(initial_radial_small_components(max_radial_points, initial_orbital_count), stat=storage_status)
        if (storage_status /= 0) error stop "read_initial_radial_wavefunctions: cannot allocate initial_radial_small_components"

        ! The origin exponent is |kappa| for a finite nucleus and sqrt(kappa**2 - (Z/c)**2) for a point nucleus.
        squared_nuclear_coupling = nuclear_charge/speed_of_light_au
        squared_nuclear_coupling = squared_nuclear_coupling*squared_nuclear_coupling
        do orbital_index = 1, initial_orbital_count
            initial_radial_large_components(:max_radial_points,orbital_index) = 0.0_real64
            initial_radial_small_components(:max_radial_points,orbital_index) = 0.0_real64
            absolute_kappa = abs(basis_kappa(orbital_index))
            if (nuclear_model_parameter_count /= 0) then
                basis_origin_exponents(orbital_index) = real(absolute_kappa, real64)
                cycle
            end if
            squared_kappa = dble(absolute_kappa*absolute_kappa)
            if (squared_kappa >= squared_nuclear_coupling) then
                basis_origin_exponents(orbital_index) = sqrt(squared_kappa - squared_nuclear_coupling)
            else
                write (output_unit, *) "read_initial_radial_wavefunctions: Imaginary gamma parameter"
                write (output_unit, *) " for ", basis_principal_n(orbital_index), basis_symmetry_labels(orbital_index), &
                    " orbital; the"
                write (output_unit, *) " point model for the nucleus"
                write (output_unit, *) " is inappropriate for Z > ", speed_of_light_au, "."
                stop
            end if
        end do
        loaded_orbital_count = 0
        call read_wavefunction_header(wavefunction_input_unit, layout, io_status)
        if (io_status /= 0) error stop "Invalid radial wavefunction header"

        if (trace_level >= 100) then
            write (*, *) "******************"
            write (*, *) " Entering lodrwfi"
            write (*, *) "******************"
        end if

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
            call read_orbital_payload(layout, stored_origin_parameter, stored_large_component, stored_small_component, &
                stored_radial_grid)
            ! Store the match at its cumulative position across kappa groups.
            preceding_group_orbital_count = 0
            do kappa_group_index = 1, kappa_group_count
                if (kappa_group_index > 1) preceding_group_orbital_count = initial_orbital_counts_by_group(kappa_group_index- &
                    1) + preceding_group_orbital_count
                do group_orbital_index = 1, initial_orbital_counts_by_group(kappa_group_index)
                    basis_orbital_index = initial_orbitals_by_group(kappa_group_index,group_orbital_index)
                    if (stored_principal_n/=basis_principal_n(basis_orbital_index) .or. &
                        stored_kappa/=basis_kappa(basis_orbital_index)) cycle
                    group_ordered_orbital_index = preceding_group_orbital_count + group_orbital_index
                    initial_orbital_origin_parameters(group_ordered_orbital_index) = stored_origin_parameter
                    initial_orbital_energy_parameters(group_ordered_orbital_index) = stored_orbital_energy
                    initial_orbital_kappa(group_ordered_orbital_index) = basis_kappa(basis_orbital_index)
                    initial_orbital_principal_n(group_ordered_orbital_index) = basis_principal_n(basis_orbital_index)
                    initial_orbital_symmetry_labels(group_ordered_orbital_index) = basis_symmetry_labels(basis_orbital_index)
                    initial_orbital_origin_exponents(group_ordered_orbital_index) = basis_origin_exponents(basis_orbital_index)
                    call interpolate_initial_orbital (stored_large_component, stored_small_component, &
                        stored_radial_point_count, stored_radial_grid, group_ordered_orbital_index, interpolated_norm)
                    if (trace_level >= 100) write (*, '(2x,i2,a2,4x,1p,1d22.15,4x,1d22.15)') &
                        initial_orbital_principal_n(group_ordered_orbital_index), &
                            initial_orbital_symmetry_labels(group_ordered_orbital_index), &
                        initial_orbital_energy_parameters(group_ordered_orbital_index)&
                        , interpolated_norm
                    if (trace_level > 1000) then
                        write (*, *) "PF              QF             RA"
                        do trace_grid_index = 1, initial_orbital_last_grid_index(group_ordered_orbital_index)
                            write (*, *) initial_radial_large_components(trace_grid_index,group_ordered_orbital_index), &
                                initial_radial_small_components(trace_grid_index,group_ordered_orbital_index), &
                                stored_radial_grid(trace_grid_index)
                        end do
                    end if
                    loaded_orbital_count = loaded_orbital_count + 1
                end do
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
        if (rmcdhf_debug_flags(3)) then
            call ensure_debug_output()
            write (angular_debug_unit, *) " orbitals renormalised;"
        end if
        ! Report an incomplete input through ierr.
        if (loaded_orbital_count < initial_orbital_count) then
            write (output_unit, *) "read_initial_radial_wavefunctions: All required orbitals not"
            write (output_unit, *) " found."
            orbital_load_status = 1
        else
            write (output_unit, *) " ... load complete;"
        end if
        close(wavefunction_input_unit)
        if (trace_level >= 100) then
            write (*, *) "Sorted order should be the same as from kapdat"
            do orbital_index = 1, initial_orbital_count
                write (*, '(2x,i2,a2,4x,1p,1d22.15,4x,1d22.15)') initial_orbital_principal_n(orbital_index), &
                    initial_orbital_symmetry_labels(orbital_index), initial_orbital_energy_parameters(orbital_index), &
                        interpolated_norm
            end do
            write (*, *)
            write (*, *) "*****************"
            write (*, *) " Leaving lodrwfi"
            write (*, *) "*****************"
        end if

        return
        return
    end subroutine read_initial_radial_wavefunctions
end module biorthogonal_initial_wavefunction_input
