! Read the settings that select CSF interactions for angular-coefficient generation.
module read_calculation_options_interface
    implicit none (type, external)

    ! Module interface
    private
    public :: read_calculation_options
contains

    ! Interactively determines data governing the generation of spin-angular co-
    ! efficients.
    !
    ! Written by Farid A. Parpia. Last revision: 19 Dec 1992
    ! Modified Xinghong He. Last revision: 30 Jun 1998
    !
    ! File shared (hard link) by mcpmpi, mcpblk
    !
    ! Updated to treat ICCUT for block
    subroutine read_calculation_options
        ! Module dependencies
        use calculation_file_units, only: angular_log_unit
        use csf_block_cutoffs, only: active_csf_cutoffs
        use calculation_input_defaults, only: nondefault_options_flag
        use standard_io_units, only: stderr_unit
        use mcp_generation_options, only: diagonal_only, use_first_order_restriction
        use hamiltonian_symmetry_blocks, only: symmetry_block_count
        use yes_no_input, only: read_yes_no
        implicit none (type, external)

        ! Local declarations
        integer :: symmetry_block_index

        ! Determine the physical effects specifications
        !
        !   Commenting out the EAL option
        active_csf_cutoffs = 0
        diagonal_only = .false.
        if (diagonal_only) then
            use_first_order_restriction = .false.
            do symmetry_block_index = 1,100
                active_csf_cutoffs(symmetry_block_index) = 0
            end do
        else
            if (nondefault_options_flag /= 0) then

                use_first_order_restriction = .true.
            else
                use_first_order_restriction = .false.
            end if
            if (use_first_order_restriction) then
                write (stderr_unit,*) "The contribution of CSFs 1 -- ICCUT will",&
                    " be treated variationally;"
                write (stderr_unit,*) "the remainder perturbatively; enter ICCUT:"
                do symmetry_block_index = 1,symmetry_block_count
                    write(stderr_unit,*) "Give ICCUT for block",symmetry_block_index
                    read *, active_csf_cutoffs(symmetry_block_index)
                    write(angular_log_unit,*) active_csf_cutoffs(symmetry_block_index), "! ICCUT FOR BLOCK",symmetry_block_index

                end do
            end if
        end if

        return
    end subroutine read_calculation_options
end module read_calculation_options_interface
