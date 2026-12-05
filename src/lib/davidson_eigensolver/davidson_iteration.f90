module davidson_iteration
    implicit none (type, external)

    ! Module interface
    private
    public :: iterate_davidson_solver
contains
    ! Solve the projected problem, test full residuals, and expand or restart the trial subspace.
    subroutine iterate_davidson_solver(operation_code, request_slots, matrix_order, solve_high_end, subspace_limit, &
        expansion_block_size, constraint_count, spectrum_end_pair_count, initial_vector_count, selected_pair_count, &
        selected_pair_indices, eigenvalue_tolerance, coefficient_tolerance, residual_tolerance, &
        iteration_limit, ritz_values, basis_vectors, basis_with_constraints, operator_basis, projected_matrix, &
        lapack_packed_copy, ritz_coefficients, real_scratch, integer_scratch, pending_pair_indices, &
        convergence_flags, previous_ritz_values, iteration_count, solver_status)
        ! Module dependencies
        use, intrinsic :: iso_fortran_env, only: real64
        use blas_lapack_interfaces, only: slamch
        use davidson_subspace_restart, only: restart_davidson_subspace
        use davidson_convergence, only: check_davidson_convergence
        use davidson_residual_expansion, only: expand_davidson_residuals
        use davidson_orthonormalization, only: orthonormalize_davidson_vectors
        use davidson_projected_matrix, only: update_davidson_projected_matrix
        use davidson_basis_transform, only: transform_davidson_basis
        use blas_lapack_interfaces, only: daxpy, dcopy, ddot, dscal, dspevx
        implicit none (type, external)

        ! Arguments
        integer, intent(inout) :: operation_code
        integer, intent(in) :: matrix_order
        integer, intent(in) :: subspace_limit
        integer  :: expansion_block_size
        integer, intent(in) :: constraint_count
        integer, intent(in) :: spectrum_end_pair_count
        integer, intent(in) :: initial_vector_count
        integer, intent(in) :: selected_pair_count
        integer, intent(in) :: iteration_limit
        integer, intent(inout) :: iteration_count
        integer, intent(inout) :: solver_status
        real(real64)  :: eigenvalue_tolerance
        real(real64)  :: coefficient_tolerance
        real(real64)  :: residual_tolerance
        logical, intent(in) :: solve_high_end
        integer, intent(out) :: request_slots(*)
        integer  :: selected_pair_indices(selected_pair_count)
        integer  :: integer_scratch(5*subspace_limit)
        integer, intent(inout) :: pending_pair_indices(subspace_limit)
        integer, intent(inout) :: convergence_flags(spectrum_end_pair_count + 1)
        real(real64), intent(inout) :: ritz_values(subspace_limit)
        real(real64)  :: basis_vectors(matrix_order*subspace_limit)
        real(real64)  :: basis_with_constraints(matrix_order*subspace_limit + constraint_count*matrix_order)
        real(real64)  :: operator_basis(matrix_order*subspace_limit)
        real(real64)  :: projected_matrix(subspace_limit*(subspace_limit + 1)/2)
        real(real64)  :: lapack_packed_copy(subspace_limit*(subspace_limit + 1)/2)
        real(real64)  :: ritz_coefficients(subspace_limit*subspace_limit)
        real(real64), intent(inout) :: real_scratch(8*subspace_limit)
        real(real64), intent(inout) :: previous_ritz_values(spectrum_end_pair_count + 1)

        ! Local declarations
        integer :: retained_ritz_count, pair_position, subspace_size, added_basis_column_count, requested_ritz_count, &
            computed_ritz_count, lapack_status, expansion_workspace_start
        integer :: convergence_screen_count, residual_candidate_count
        real(real64) :: lapack_abs_tolerance
        logical :: first_iteration, screening_passed, iteration_limit_reached
        logical :: residuals_converged

        save first_iteration, screening_passed, retained_ritz_count, pair_position, subspace_size, added_basis_column_count, &
            requested_ritz_count, lapack_abs_tolerance, computed_ritz_count, lapack_status, expansion_workspace_start
        iteration_limit_reached = .false.
        select case (operation_code)
        case (1)
            ! Restore the working Ritz values, then orthonormalize the correction vectors.
            if (solve_high_end) call dscal (spectrum_end_pair_count, -1.0_real64, ritz_values, 1)
            do pair_position = 1, added_basis_column_count
                ritz_values(pending_pair_indices(pair_position)) = ritz_values(pending_pair_indices(pair_position)) &
                    + real_scratch(subspace_limit+pending_pair_indices(pair_position))
            end do
            expansion_workspace_start = subspace_size*matrix_order + 1

            call orthonormalize_davidson_vectors (matrix_order, constraint_count + subspace_size, added_basis_column_count, &
                real_scratch(subspace_limit+1), basis_with_constraints)
            request_slots(1) = added_basis_column_count
            request_slots(2) = subspace_size + 1
            request_slots(3) = subspace_size + 1
            operation_code = 3
            return
        case (3)
            ! Apply the spectral sign to the new products and append the projection columns.
            if (solve_high_end) call dscal (matrix_order*added_basis_column_count, -1.0_real64, &
                operator_basis(expansion_workspace_start), 1)
            call update_davidson_projected_matrix (matrix_order, subspace_limit, subspace_size, added_basis_column_count, &
                basis_vectors, operator_basis, projected_matrix)

            subspace_size = subspace_size + added_basis_column_count
            iteration_count = iteration_count + 1

            iteration_limit_reached = iteration_count > iteration_limit
            if (iteration_limit_reached) then
                ! Discard this expansion and return the last solved Ritz approximation with status 2048.
                solver_status = solver_status + 2048
                iteration_count = iteration_count - 1
                subspace_size = subspace_size - added_basis_column_count
            end if
        case default
            pair_position = 1
            if (spectrum_end_pair_count > 0) then
                ritz_values(:spectrum_end_pair_count) = 1.0e30_real64
                convergence_flags(:spectrum_end_pair_count) = 0
                pair_position = spectrum_end_pair_count + 1
            end if
            first_iteration = .true.
            subspace_size = initial_vector_count
            added_basis_column_count = subspace_size
            ! Leave at least three columns available after restarting.
            retained_ritz_count = max(subspace_limit/2,2*spectrum_end_pair_count)
            retained_ritz_count = min(retained_ritz_count,subspace_limit - 3)
        end select

        if (.not. iteration_limit_reached) then
            ! Request the lowest working Ritz roots, including neighbors needed by the correction step.
            requested_ritz_count = min(subspace_size,retained_ritz_count)
            lapack_abs_tolerance = slamch("S")
            call dcopy (requested_ritz_count, ritz_values, 1, previous_ritz_values, 1)
            ! DSPEVX overwrites its packed input, so solve on a copy of the projection.
            call dcopy ((subspace_size*(subspace_size + 1))/2, projected_matrix, 1, lapack_packed_copy, 1)
            call dspevx ("Vectors also", "In a range", "Upper triangular", subspace_size, lapack_packed_copy, &
                -1.0_real64, -1.0_real64, 1, requested_ritz_count, lapack_abs_tolerance, computed_ritz_count, &
                ritz_values, ritz_coefficients, subspace_size, real_scratch, integer_scratch, pending_pair_indices, &
                lapack_status)
            solver_status = -abs(lapack_status)
            if (solver_status /= 0) then
                operation_code = 0
                return
            end if
            convergence_screen_count = added_basis_column_count
            screening_passed = check_davidson_convergence(subspace_size, spectrum_end_pair_count, selected_pair_count, &
                selected_pair_indices, ritz_coefficients, ritz_values, convergence_flags, eigenvalue_tolerance, &
                coefficient_tolerance, &
                real_scratch, integer_scratch, previous_ritz_values, convergence_screen_count, pending_pair_indices)
            if (subspace_size < matrix_order) then
                ! Test every target's actual residual before acceptance. If the convergence
                ! screen produced a priority list, append the remaining targets after it.
                if (screening_passed) then
                    residual_candidate_count = selected_pair_count
                    pending_pair_indices(:selected_pair_count) = selected_pair_indices(:selected_pair_count)
                else
                    residual_candidate_count = convergence_screen_count
                    do pair_position = 1, selected_pair_count
                        if (convergence_flags(selected_pair_indices(pair_position)) == 0) cycle
                        residual_candidate_count = residual_candidate_count + 1
                        pending_pair_indices(residual_candidate_count) = selected_pair_indices(pair_position)
                    end do
                end if
                if (subspace_size == subspace_limit) then
                    call restart_davidson_subspace (matrix_order, retained_ritz_count, subspace_size, real_scratch, basis_vectors, &
                        operator_basis, projected_matrix, ritz_coefficients, ritz_values)
                end if
                call expand_davidson_residuals (matrix_order, spectrum_end_pair_count, subspace_limit, expansion_block_size, &
                    subspace_size, residual_tolerance, residual_candidate_count, pending_pair_indices, &
                    ritz_coefficients, ritz_values, &
                    previous_ritz_values, operator_basis, basis_vectors, convergence_flags, real_scratch, &
                    real_scratch(subspace_limit+1), residuals_converged)

                if (.not. residuals_converged) then
                    added_basis_column_count = residual_candidate_count
                    ! Prepare the Ritz values used by the preconditioner for the original matrix.
                    do pair_position = 1, added_basis_column_count
                        ritz_values(pending_pair_indices(pair_position)) = &
                            ritz_values(pending_pair_indices(pair_position)) &
                            - real_scratch(subspace_limit+pending_pair_indices(pair_position))
                    end do
                    if (solve_high_end) call dscal (spectrum_end_pair_count, -1.0_real64, ritz_values, 1)

                    request_slots(1) = added_basis_column_count
                    request_slots(2) = subspace_size + 1
                    request_slots(3) = subspace_size + 1
                    operation_code = 1
                    return
                end if
            end if
        end if

        do pair_position = 1, spectrum_end_pair_count
            previous_ritz_values(pair_position) = abs(previous_ritz_values(pair_position) &
                - ritz_values(pair_position))
        end do

        ! Form full-space Ritz vectors and their images with the same coefficients.
        call transform_davidson_basis (matrix_order, subspace_size, spectrum_end_pair_count, ritz_coefficients, real_scratch, &
            basis_vectors)
        call transform_davidson_basis (matrix_order, subspace_size, spectrum_end_pair_count, ritz_coefficients, real_scratch, &
            operator_basis)
        ! Use the first column after the returned products as scratch for the final residuals.
        do pair_position = 1, spectrum_end_pair_count
            call dcopy (matrix_order, operator_basis((pair_position-1)*matrix_order+1), 1, &
                operator_basis(spectrum_end_pair_count*matrix_order+1), 1)
            call daxpy (matrix_order, (-ritz_values(pair_position)), &
                basis_vectors((pair_position-1)*matrix_order+1), 1, &
                operator_basis(spectrum_end_pair_count*matrix_order+1), 1)
            real_scratch(pair_position) = ddot(matrix_order,operator_basis(spectrum_end_pair_count*matrix_order+1),1, &
                operator_basis(spectrum_end_pair_count*matrix_order+1),1)
            real_scratch(pair_position) = sqrt(real_scratch(pair_position))
        end do
        operation_code = 0
        return
    end subroutine iterate_davidson_solver
end module davidson_iteration
