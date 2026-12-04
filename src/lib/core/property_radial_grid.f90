! Physical options and radial-grid initialization used by atomic property calculations.
module property_radial_grid
    use input_error_handling, only: flush_answer_prompt, separate_answer
    implicit none (type, external)
    private
    public :: initialize_property_radial_grid
contains
    ! The caller loads the nuclear model before choosing the property grid.
    subroutine initialize_property_radial_grid
        use, intrinsic :: iso_fortran_env, only: input_unit, output_unit, real64
        use grasp_parameters, only: max_radial_points
        use hamiltonian_correction_flags, only: use_first_order_csf_perturbation
        use atomic_calculation_state, only: working_tolerance, nuclear_charge, speed_of_light_au, vacuum_speed_of_light_au
        use calculation_input_defaults, only: nondefault_options_flag
        use first_order_csf_cutoffs, only: first_order_csf_cutoff
        use radial_grid_state, only: radial_point_count, radial_grid_scale, transformed_grid_step, asymptotic_grid_step
        use nuclear_model_parameters_state, only: nuclear_model_parameter_count
        use yes_no_input, only: read_yes_no
        use radial_stencil_weights, only: initialize_radial_stencil_weights
        use radial_grid_setup, only: initialize_radial_grid
        implicit none (type, external)

        logical :: revise_light_speed
        logical :: enable_first_order_perturbation, revise_grid_parameters

        if (nondefault_options_flag /= 0) then
            write (output_unit, *) "The physical speed of light in"
            write (output_unit, *) " atomic units is", vacuum_speed_of_light_au, ";"
            revise_light_speed = read_yes_no("revise this value? (y/n)")
            if (revise_light_speed) then
                write (output_unit, *) "Enter the revised value:"
                call flush_answer_prompt()
                read (input_unit, *) speed_of_light_au
                call separate_answer()
            else
                speed_of_light_au = vacuum_speed_of_light_au
            end if
        else
            speed_of_light_au = vacuum_speed_of_light_au
        end if
        if (nondefault_options_flag /= 0) then
            write (output_unit, *) "Treat contributions of some CSFs"
            enable_first_order_perturbation = read_yes_no("as first-order perturbations? (y/n)")
            if (enable_first_order_perturbation) then
                use_first_order_csf_perturbation = .true.
                write (output_unit, *) "The contribution of CSFs"
                write (output_unit, *) " 1 -- ICCUT will be treated"
                write (output_unit, *) " variationally; the remainder"
                write (output_unit, *) " perturbatively; enter ICCUT:"
                call flush_answer_prompt()
                read (input_unit, *) first_order_csf_cutoff
                call separate_answer()
            else
                use_first_order_csf_perturbation = .false.
                first_order_csf_cutoff = 0
            end if
        else
            use_first_order_csf_perturbation = .false.
            first_order_csf_cutoff = 0
        end if
        ! The point-nucleus default uses up to 220 points. Finite nuclei use the full grid capacity.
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
            write (output_unit, *) "The default radial grid parameters"
            write (output_unit, *) " for this case are:"
            write (output_unit, *) " RNT = ", radial_grid_scale, ";"
            write (output_unit, *) " H = ", transformed_grid_step, ";"
            write (output_unit, *) " HP = ", asymptotic_grid_step, ";"
            write (output_unit, *) " N = ", radial_point_count, ";"
            revise_grid_parameters = read_yes_no("revise these values? (y/n)")
            if (revise_grid_parameters) then
                write (output_unit, *) "Enter RNT:"
                call flush_answer_prompt()
                read (input_unit, *) radial_grid_scale
                call separate_answer()
                write (output_unit, *) "Enter H:"
                call flush_answer_prompt()
                read (input_unit, *) transformed_grid_step
                call separate_answer()
                write (output_unit, *) "Enter HP:"
                call flush_answer_prompt()
                read (input_unit, *) asymptotic_grid_step
                call separate_answer()
                write (output_unit, *) "Enter N:"
                call flush_answer_prompt()
                read (input_unit, *) radial_point_count
                call separate_answer()
            end if
        end if
        ! Derive the working tolerance from the final transformed-grid step.
        working_tolerance = transformed_grid_step**6
        call initialize_radial_stencil_weights
        call initialize_radial_grid
    end subroutine initialize_property_radial_grid
end module property_radial_grid
