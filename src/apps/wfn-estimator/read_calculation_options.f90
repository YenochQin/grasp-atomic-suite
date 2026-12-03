! Read nuclear and grid settings and initialize the radial grid and nuclear potential.
module read_calculation_options_interface
    implicit none (type, external)

    ! Module interface
    private
    public :: read_calculation_options
contains

    subroutine read_calculation_options
        ! Module dependencies
        use, intrinsic :: iso_fortran_env, only: input_unit
        use, intrinsic :: iso_fortran_env, only: real64
        use nucleus_data_format, only: nucleus_data_filename
        use standard_io_units, only: stderr_unit
        use atomic_calculation_state, only: working_tolerance, max_radial_points, nuclear_charge, speed_of_light_au, &
            vacuum_speed_of_light_au
        use calculation_input_defaults, only: nondefault_options_flag
        use radial_grid_state, only: radial_grid_scale, transformed_grid_step, asymptotic_grid_step, radial_point_count
        use nuclear_model_parameters_state, only: nuclear_model_parameter_count
        use yes_no_input, only: read_yes_no
        use nucleus_data_input, only: read_nucleus_data
        use radial_stencil_weights, only: initialize_radial_stencil_weights
        use radial_grid_setup, only: initialize_radial_grid
        use nuclear_coulomb_potential, only: calculate_nuclear_coulomb_potential
        implicit none (type, external)

        ! Local declarations
        logical :: revise_setting

        call read_nucleus_data (nucleus_data_filename)
        ! The point-nucleus default uses up to 220 points. The finite-nucleus default uses the full radial grid capacity.
        speed_of_light_au = vacuum_speed_of_light_au
        if (nuclear_model_parameter_count == 0) then
            radial_grid_scale = exp((-65.0_real64/16.0_real64))/nuclear_charge
            transformed_grid_step = 0.5_real64**4
            radial_point_count = min(220,max_radial_points)
        else
            radial_grid_scale = 2.0e-6_real64/nuclear_charge
            transformed_grid_step = 5.0e-2_real64
            radial_point_count = max_radial_points
        end if
        asymptotic_grid_step = 0.0_real64
        if (nondefault_options_flag /= 0) then
            write (stderr_unit, *) "Change the default speed of light ", &
                "or radial grid parameters?"
            revise_setting = read_yes_no()
            if (revise_setting) then
                write (stderr_unit, *) "The physical speed of light in ", &
                    "atomic units is", vacuum_speed_of_light_au, ";"
                write (stderr_unit, *) "revise this value?"
                revise_setting = read_yes_no()
                if (revise_setting) then
                    write (stderr_unit, *) "Enter the revised value:"
                    read (input_unit, *) speed_of_light_au
                end if
                write (stderr_unit, *) "The default radial grid parameters ", &
                    "for this case are:"
                write (stderr_unit, *) " RNT = ", radial_grid_scale, ";"
                write (stderr_unit, *) " H = ", transformed_grid_step, ";"
                write (stderr_unit, *) " HP = ", asymptotic_grid_step, ";"
                write (stderr_unit, *) " N = ", radial_point_count, ";"
                write (stderr_unit, *) "revise these values?"
                revise_setting = read_yes_no()
                if (revise_setting) then
                    write (stderr_unit, *) "Enter RNT:"
                    read (input_unit, *) radial_grid_scale
                    write (stderr_unit, *) "Enter H:"
                    read (input_unit, *) transformed_grid_step
                    write (stderr_unit, *) "Enter HP:"
                    read (input_unit, *) asymptotic_grid_step
                    write (stderr_unit, *) "Enter N:"
                    read (input_unit, *) radial_point_count
                end if
            end if
        end if
        ! Compute the working tolerance from the final transformed grid step, including any user change.
        working_tolerance = transformed_grid_step**6
        call initialize_radial_stencil_weights
        call initialize_radial_grid
        call calculate_nuclear_coulomb_potential
        return
    end subroutine read_calculation_options
end module read_calculation_options_interface
