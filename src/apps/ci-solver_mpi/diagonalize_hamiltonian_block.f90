! Solve for the requested eigenpairs of a Hamiltonian symmetry block.
module diagonalize_hamiltonian_block_interface
    implicit none (type, external)

    ! Module interface
    private
    public :: diagonalize_hamiltonian_block
contains

    ! Use the stored energy shift directly for a one-CSF block. Use LAPACK for small blocks.
    ! Larger blocks use Davidson with a storage mode chosen from the matrix size.
    subroutine diagonalize_hamiltonian_block(iatjpo, iaspar, nelmnt_a, dense_initial_csf_limit, in_memory_matrix_element_limit)
        ! Module dependencies
        use, intrinsic :: iso_fortran_env, only: output_unit
        use calculation_file_units, only: summary_output_unit
        use, intrinsic :: iso_fortran_env, only: real64, int64
        use array_memory_management, only: alloc, dalloc
        use eigenstate_expansions, only: hamiltonian_energy_shift, shifted_eigenvalues, csf_mixing_coefficients
        use rci_matrix_file_position, only: nposition
        use sparse_hamiltonian_storage, only: stored_matrix_element_count, hamiltonian_values, stored_segment_end_offsets, &
            matrix_partner_indices
        use orbital_csf_basis, only: csf_count
        use selected_level_indices, only: active_level_indices, active_level_count, highest_active_level_index
        use ci_restart_units, only: restart_matrix_unit
        use standard_io_units, only: stderr_unit
        use mpi_state, only: mpi_error_code, mpi_process_count, mpi_rank

        ! Procedure interfaces
        use multiply_sparse_hamiltonian_interface, only: multiply_sparse_hamiltonian

        ! Module dependencies
        use sparse_symmetric_matvec, only: multiply_sparse_symmetric_matrix

        ! Procedure interfaces
        use multiply_restart_hamiltonian_interface, only: multiply_restart_hamiltonian

        ! Module dependencies
        use file_positioning, only: position_calculation_file
        use real_vector_initialization, only: initialize_real_vector

        ! Procedure interfaces
        use initialize_sparse_eigenvectors_interface, only: initialize_sparse_eigenvectors

        ! Module dependencies
        use davidson_eigensolver, only: davidson_matrix_vector_operator, solve_davidson_eigenpairs
        use sparse_eigensolver_initial_basis, only: estimate_sparse_initial_basis

        ! Procedure interfaces
        use initialize_dense_eigenvectors_interface, only: initialize_dense_eigenvectors

        ! Module dependencies
        use csf_quantum_queries, only: csf_total_j_code, csf_parity_code
        use mpi_sparse_matrix_product, only: multiply_mpi_sparse_matrix

        ! Procedure interfaces
        use blas_lapack_interfaces, only: dcopy, dspevx, dswap

        ! Module dependencies
        use mpi_initial_eigenvectors, only: estimate_mpi_initial_eigenvectors
        use mpi_utilities, only: allreduce_mpi_real_sum
        use mpi_utilities, only: finalize_mpi_runtime

        ! Procedure interfaces
        use blas_lapack_interfaces, only: dlamch
        implicit none (type, external)

        ! Arguments
        integer, intent(out) :: iatjpo
        integer, intent(out) :: iaspar
        integer(int64), intent(in) :: nelmnt_a

        integer, intent(in) :: dense_initial_csf_limit, in_memory_matrix_element_limit

        !  Local declarations
        integer(int64) :: nstore_s, nstore_d, matrix_offset, ndense_l
        integer :: row_count, i, ndense, file_csf_count, iccutdum, file_mpi_rank, file_mpi_process_count, iofset, nelc, ir, &
            nvecmn, nvex, m, info, loc, imv, subspace_limit, real_workspace_size, integer_workspace_size, &
            iteration_limit, expansion_block_size, nend, lowest_pair_index, highest_pair_index, initial_vector_count, &
            iteration_count, matrix_vector_product_count, j, ia, idummy
        real(real64) :: elsto,  dummy, &
            diatmp, eigenvalue_tolerance, coefficient_tolerance, residual_tolerance, dmungo, amax, &
            & wa, abstol

        logical :: solve_high_end, ldisc, sparse
        real(real64), pointer :: w(:), z(:), real_workspace(:), matrix_diagonal(:)
        integer, pointer :: integer_workspace(:), ifail(:), selected_pair_indices(:)

        abstol = 2*dlamch("S")
        if (mpi_rank == 0) write (output_unit, *) "Calling maneig..."

        ! The restart block contains a header followed by the rows assigned to this rank.

        row_count = (csf_count - mpi_rank - 1 + mpi_process_count)/mpi_process_count
        if (csf_count < mpi_process_count) row_count = csf_count/(mpi_rank + 1)
        call position_calculation_file (0, restart_matrix_unit, nposition)

        if (csf_count == 1) then
            if (mpi_rank == 0) write (summary_output_unit, *) "Trivial eigenvalue problem."

            ! The one-CSF state has unit amplitude and zero energy relative to the block shift.

            allocate(shifted_eigenvalues(1))
            allocate(csf_mixing_coefficients(1))
            shifted_eigenvalues(1) = 0.0_real64
            csf_mixing_coefficients(1) = 1.0_real64

            ! Advance past the restart header and rows for this block.
            do i = 1, row_count + 1
                read (restart_matrix_unit)
            end do

        else
            if(mpi_rank==0) write(*,*) "ncf=",csf_count, " iolpck=", dense_initial_csf_limit
            if (csf_count <= dense_initial_csf_limit) then
                if (mpi_rank == 0) then
                    write (output_unit, *) &
                        "LAPACK routine DSPEVX selected for eigenvalue problem."
                    write (summary_output_unit, *) &
                        "LAPACK routine DSPEVX selected for eigenvalue problem."
                end if

                ! Allocate packed triangular storage for LAPACK.

                ndense = (csf_count*(csf_count + 1))/2
                allocate(hamiltonian_values(ndense))
                call initialize_real_vector (ndense, 0.0_real64, hamiltonian_values, 1)


                call alloc (real_workspace, csf_count,"real_workspace", "diagonalize_hamiltonian_block" )
                allocate(matrix_partner_indices(csf_count))
                read (restart_matrix_unit) file_csf_count, iccutdum, file_mpi_rank, file_mpi_process_count
                if (csf_count/=file_csf_count .or. mpi_rank/=file_mpi_rank .or. file_mpi_process_count/=mpi_process_count) stop &
                    "diagonalize_hamiltonian_block:1"

                do i = mpi_rank + 1, csf_count, mpi_process_count
                    matrix_offset = int(i,int64)*(i - 1)/2
                    read (restart_matrix_unit) nelc, elsto, (real_workspace(ir),ir=1,nelc), (matrix_partner_indices(ir),ir=1,&
                        nelc)
                    ! Each stored row ends with its diagonal entry.
                    do ir = 1, nelc - 1
                        hamiltonian_values(matrix_offset+matrix_partner_indices(ir)) = real_workspace(ir)
                    end do
                    hamiltonian_values(matrix_offset+matrix_partner_indices(nelc)) = &
                        real_workspace(nelc) - hamiltonian_energy_shift

                end do

                call dalloc (real_workspace, "real_workspace", "diagonalize_hamiltonian_block")
                deallocate(matrix_partner_indices)

                ! Combine the packed matrix across ranks for LAPACK.

                call allreduce_mpi_real_sum (hamiltonian_values, ndense)

                ! Solve for the interval from the lowest to the highest requested eigenpair.

                nvecmn = csf_count
                do i = 1, active_level_count
                    nvecmn = min(nvecmn,active_level_indices(i))
                end do
                nvex = highest_active_level_index - nvecmn + 1
                call alloc (w, nvex, "W", "diagonalize_hamiltonian_block")
                call alloc (z, csf_count*nvex,"Z", "diagonalize_hamiltonian_block" )
                call alloc (real_workspace, csf_count*8,"real_workspace", "diagonalize_hamiltonian_block" )
                call alloc (integer_workspace, csf_count*5,"integer_workspace", "diagonalize_hamiltonian_block" )
                call alloc (ifail, csf_count, "IFAIL", "diagonalize_hamiltonian_block")
                call dspevx ("V", "I", "U", csf_count, hamiltonian_values, dummy, dummy, nvecmn, highest_active_level_index&
                    , abstol, m, w, z, csf_count, real_workspace, integer_workspace, ifail, info)
                if (info /= 0)                                             &
                    call finalize_mpi_runtime("maneig: Failure in DSPEVX [LAPACK]",mpi_rank)
                call dalloc (real_workspace, "real_workspace", "diagonalize_hamiltonian_block")
                call dalloc (integer_workspace, "integer_workspace", "diagonalize_hamiltonian_block")
                call dalloc (ifail, "IFAIL", "diagonalize_hamiltonian_block")
                deallocate(hamiltonian_values)

                ! Keep only the requested eigenpairs.

                allocate(shifted_eigenvalues(active_level_count))
                allocate(csf_mixing_coefficients(int(csf_count,int64)*active_level_count))

                do i = 1, active_level_count
                    loc = active_level_indices(i)
                    shifted_eigenvalues(i) = w(loc - nvecmn + 1)
                    iofset = csf_count*(i - 1)
                    loc = csf_count*(loc - nvecmn)
                    call dcopy (csf_count, z(loc + 1:loc+(csf_count)), 1, csf_mixing_coefficients(iofset+1:iofset+(csf_count)), 1)
                end do
                call dalloc (w, "W", "diagonalize_hamiltonian_block")
                call dalloc (z, "Z", "diagonalize_hamiltonian_block")

            else

                if (mpi_rank == 0) write (summary_output_unit,*)"solve_davidson_eigenpairs routine selected" &
                    //" for eigenvalue problem;"
                if (mpi_rank == 0) print *,"zou: nelmnt",stored_matrix_element_count

                ! Use the largest sparse element count across ranks and estimate the packed dense count per rank.

                nstore_s = nelmnt_a
                nstore_d = (int(csf_count,int64)+mpi_process_count-1)/mpi_process_count
                nstore_d = nstore_d*((int(csf_count,int64)+1)/2)
                if (mpi_rank == 0) write(*,*) "nstore_s=", nstore_s,   &
                    "nstore_d=", nstore_d, "nincor=", in_memory_matrix_element_limit
                ldisc = .false.
                if ( nstore_s > in_memory_matrix_element_limit) then
                    ldisc =.true.
                    sparse=.true.
                else

                    if (nstore_s < nstore_d ) then
                        sparse = .true.
                    else
                        sparse = .false.
                    end if
                end if

                call alloc (matrix_diagonal,csf_count,"matrix_diagonal", "diagonalize_hamiltonian_block")
                call initialize_real_vector (csf_count, 0.0_real64, matrix_diagonal, 1)
                if (ldisc) then
                    if (mpi_rank == 0)  then
                        write (*, *) " matrix stored on disc;"
                        write (summary_output_unit, *) " matrix stored on disc;"
                    end if

                    ! In disk mode retain the diagonal and stream sparse rows from the restart file.

                    imv = 1

                    print *, mpi_rank, "Reading diagonal, unit imcdf =", restart_matrix_unit
                    read (restart_matrix_unit) file_csf_count, iccutdum, file_mpi_rank, file_mpi_process_count
                    if (csf_count/=file_csf_count .or. mpi_rank/=file_mpi_rank .or. file_mpi_process_count/=mpi_process_count) &
                        & stop &
                        "diagonalize_hamiltonian_block:2"

                    do i = mpi_rank + 1, csf_count, mpi_process_count
                        read (restart_matrix_unit) nelc, elsto, (dummy,ir=2,nelc), diatmp, &
                            (idummy, ir=1,nelc)
                        matrix_diagonal(i) = diatmp - hamiltonian_energy_shift
                    end do
                    print *, " finished"
                else
                    ldisc = .false.
                    if (sparse) then

                        ! Read the restart rows into sparse storage.
                        if (mpi_rank == 0) then
                            write (summary_output_unit, *) " sparse matrix stored in memory"
                            write ( *, *) " sparse matrix stored in memory"
                        end if

                        imv = 2
                        write (output_unit, *) "nelmnt = ", stored_matrix_element_count
                        allocate(hamiltonian_values(stored_matrix_element_count))
                        allocate(matrix_partner_indices(stored_matrix_element_count))
                        allocate(stored_segment_end_offsets(0:csf_count))
                        matrix_offset = 0_int64
                        stored_segment_end_offsets = 0_int64

                        read (restart_matrix_unit) file_csf_count, iccutdum, file_mpi_rank, file_mpi_process_count
                        if (csf_count/=file_csf_count .or. mpi_rank/=file_mpi_rank .or. file_mpi_process_count/=mpi_process_count) &
                            stop "diagonalize_hamiltonian_block:3"
                        do i = mpi_rank + 1, csf_count, mpi_process_count
                            read (restart_matrix_unit) nelc, elsto, (hamiltonian_values(ir+matrix_offset),ir=1,nelc), (&
                                matrix_partner_indices(ir + matrix_offset),ir=1,nelc)
                            matrix_offset = matrix_offset + nelc
                            hamiltonian_values(matrix_offset) = hamiltonian_values(matrix_offset) - hamiltonian_energy_shift
                            matrix_diagonal(i) = hamiltonian_values(matrix_offset)
                            stored_segment_end_offsets(i) = matrix_offset
                        end do
                    else
                        ! Read the restart rows into packed dense storage.
                        if (mpi_rank == 0) then
                            write (summary_output_unit,*) " full matrix stored in in memory"
                            write ( *,*) " full matrix stored in in memory"
                        end if

                        imv = 3

                        ! Count the packed lower-triangular entries assigned to this rank.

                        ndense_l = 0
                        do i = mpi_rank + 1, csf_count, mpi_process_count
                            ndense_l = ndense_l + i
                        end do

                        allocate(hamiltonian_values(ndense_l))
                        hamiltonian_values = 0.0_real64
                        call alloc (real_workspace, csf_count, "real_workspace", "diagonalize_hamiltonian_block")
                        allocate(matrix_partner_indices(csf_count))

                        read (restart_matrix_unit) file_csf_count, iccutdum, file_mpi_rank, file_mpi_process_count
                        if (csf_count/=file_csf_count .or. mpi_rank/=file_mpi_rank .or. file_mpi_process_count/=mpi_process_count) &
                            stop "diagonalize_hamiltonian_block:4"

                        matrix_offset = 0_int64
                        do i = mpi_rank + 1, csf_count, mpi_process_count
                            read (restart_matrix_unit) nelc, elsto, (real_workspace(ir),ir=1,nelc), (matrix_partner_indices(ir),&
                                ir=1,nelc)
                            real_workspace(nelc) = real_workspace(nelc) - hamiltonian_energy_shift
                            matrix_diagonal(i) = real_workspace(nelc)
                            do ir = 1, nelc
                                hamiltonian_values(matrix_offset+matrix_partner_indices(ir)) = real_workspace(ir)
                            end do
                            matrix_offset = matrix_offset + i
                        end do
                        call dalloc (real_workspace, "real_workspace", "diagonalize_hamiltonian_block")
                        deallocate(matrix_partner_indices)

                    end if
                end if

                ! Collect the complete diagonal on every rank.

                call allreduce_mpi_real_sum (matrix_diagonal, csf_count)
                ! Choose the maximum Davidson subspace dimension.
                subspace_limit = min(csf_count,2*highest_active_level_index + 60)
                real_workspace_size = 2*csf_count*subspace_limit + subspace_limit*subspace_limit*2 + 11*subspace_limit + &
                    highest_active_level_index
                call alloc (real_workspace, real_workspace_size, "real_workspace", "diagonalize_hamiltonian_block")
                real_workspace(1:real_workspace_size) = 0.0_real64
                integer_workspace_size = 6*subspace_limit + highest_active_level_index
                call alloc (integer_workspace, integer_workspace_size, "integer_workspace", "diagonalize_hamiltonian_block")
                eigenvalue_tolerance = 1.0e-17_real64

                coefficient_tolerance = 1.0e-9_real64
                residual_tolerance = 1.0e-9_real64

                iteration_limit = max(highest_active_level_index*100,csf_count/10)
                call alloc (selected_pair_indices, subspace_limit,"selected_pair_indices", "diagonalize_hamiltonian_block" )

                allocate(shifted_eigenvalues(highest_active_level_index))
                allocate(csf_mixing_coefficients(int(csf_count,int64)*highest_active_level_index))

                dmungo = 10.0e99_real64
                call initialize_real_vector (highest_active_level_index, dmungo, shifted_eigenvalues, 1)

                ! Compute the eigenpairs in each block

                nvex = highest_active_level_index
                if (ldisc) then
                    expansion_block_size = nvex
                else
                    expansion_block_size = 1
                end if
                nend = csf_count*nvex

                lowest_pair_index = 1
                highest_pair_index = nvex
                initial_vector_count = nvex
                ! Call Davidson eigensolver
                select case (imv)
                case (1)
                    ! Use the restart file for sparse matrix-vector products.
                    if (mpi_rank == 0) print *, " Sparse - Disk, iniestsd"
                    call position_calculation_file (0, restart_matrix_unit, nposition)
                    call initialize_sparse_eigenvectors (dense_initial_csf_limit, csf_count, mpi_rank, mpi_process_count, &
                        & initial_vector_count, &
                        & real_workspace, &
                        & restart_matrix_unit, &
                        hamiltonian_energy_shift)
                    print *, "Returned from iniestsd "
                    if (csf_count> dense_initial_csf_limit) then
                        print *, "Calling solve_davidson_eigenpairs"
                        call solve_davidson_eigenpairs (multiply_restart_hamiltonian,csf_count,subspace_limit,matrix_diagonal, &
                            & lowest_pair_index, &
                            & highest_pair_index,            &
                            selected_pair_indices,initial_vector_count,expansion_block_size,eigenvalue_tolerance, &
                            & coefficient_tolerance, &
                            & residual_tolerance,iteration_limit,   &
                            real_workspace,real_workspace_size,integer_workspace,integer_workspace_size,solve_high_end, &
                            & iteration_count, &
                            matrix_vector_product_count,mpi_error_code)
                    end if

                case (2)
                    ! Use in-memory sparse matrix-vector products.
                    if (mpi_rank == 0) print *, " Sparse - Memory, iniestmpi"
                    call estimate_mpi_initial_eigenvectors (dense_initial_csf_limit, &
                        & csf_count,initial_vector_count,real_workspace, &
                        & hamiltonian_values, &
                        & stored_segment_end_offsets,matrix_partner_indices)
                    if(csf_count> dense_initial_csf_limit) then
                        call solve_davidson_eigenpairs (multiply_mpi_sparse_matrix,csf_count,subspace_limit,matrix_diagonal, &
                            & lowest_pair_index,highest_pair_index,        &
                            selected_pair_indices,initial_vector_count,expansion_block_size,eigenvalue_tolerance, &
                            & coefficient_tolerance, &
                            & residual_tolerance,iteration_limit,   &
                            real_workspace,real_workspace_size,integer_workspace,integer_workspace_size,solve_high_end, &
                            & iteration_count, &
                            matrix_vector_product_count,mpi_error_code)
                    end if

                    deallocate(hamiltonian_values, matrix_partner_indices, stored_segment_end_offsets)

                case (3)
                    ! Use in-memory dense matrix-vector products.
                    if (mpi_rank == 0) print *, " Dense - Memory, iniestdm"
                    call initialize_dense_eigenvectors &
                        & (dense_initial_csf_limit,csf_count,initial_vector_count,real_workspace,hamiltonian_values)
                    if (csf_count> dense_initial_csf_limit) then
                        call solve_davidson_eigenpairs (multiply_sparse_hamiltonian,csf_count,subspace_limit,matrix_diagonal, &
                            & lowest_pair_index, &
                            & highest_pair_index,            &
                            selected_pair_indices,initial_vector_count,expansion_block_size,eigenvalue_tolerance, &
                            & coefficient_tolerance, &
                            & residual_tolerance,iteration_limit, &
                            real_workspace,real_workspace_size,integer_workspace,integer_workspace_size,solve_high_end, &
                            & iteration_count, &
                            matrix_vector_product_count,mpi_error_code)
                    end if
                    deallocate(hamiltonian_values)
                end select
                call dalloc (matrix_diagonal, "matrix_diagonal", "diagonalize_hamiltonian_block")
                call dalloc (integer_workspace, "integer_workspace", "diagonalize_hamiltonian_block")
                call dalloc (selected_pair_indices, "selected_pair_indices", "diagonalize_hamiltonian_block")
                if (mpi_rank == 0) then
                    write (summary_output_unit, *) " ", iteration_count, " iterations;"
                    write (summary_output_unit, *) " ", matrix_vector_product_count, " matrix-vector multiplies."
                end if
                if (mpi_error_code /= 0) then
                    write (stderr_unit, *) "diagonalize_hamiltonian_block: Returned from solve_davidson_eigenpairs with"
                    write (stderr_unit, *) " IERR = ", mpi_error_code, "."
                    stop "diagonalize_hamiltonian_block: solve_davidson_eigenpairs wrong"
                end if

                ! Put the eigenpairs in order, overwriting as necessary

                call dcopy (nvex, real_workspace(nend+1:nend+(nvex)), 1, shifted_eigenvalues, 1)
                call dcopy (csf_count*nvex, real_workspace(1:csf_count*nvex), 1, csf_mixing_coefficients, 1)
                call dalloc (real_workspace, "real_workspace", "diagonalize_hamiltonian_block")

                ! Rearrange and reallocate storage for the eigenpairs
                ! as necessary

                if (active_level_count < highest_active_level_index) then
                    call alloc (integer_workspace, highest_active_level_index, "integer_workspace", "diagonalize_hamiltonian_block")
                    do i = 1, highest_active_level_index
                        integer_workspace(i) = i
                    end do
                    do i = 1, active_level_count
                        iofset = active_level_indices(i)
                        loc = integer_workspace(i)
                        if (iofset == loc) cycle
                        call dswap (1, shifted_eigenvalues(iofset:(iofset)+((1)-1)), 1, shifted_eigenvalues(i:(i)+((1)-1)), 1)
                        integer_workspace(i) = integer_workspace(iofset)
                        integer_workspace(iofset) = loc
                        iofset = csf_count*(iofset - 1)
                        loc = csf_count*(i - 1)
                        call dswap (csf_count, csf_mixing_coefficients(iofset+1:iofset+(csf_count)), 1, &
                            & csf_mixing_coefficients(loc+1:loc+(csf_count)), 1)
                    end do
                    call dalloc (integer_workspace, "integer_workspace", "diagonalize_hamiltonian_block")
                    shifted_eigenvalues = shifted_eigenvalues(:active_level_count)
                    csf_mixing_coefficients = csf_mixing_coefficients(:int(csf_count,int64)*active_level_count)

                end if

            end if

        end if

        ! Use the dominant CSF to assign symmetry and fix the sign of each eigenvector.
        do j = 1, active_level_count

            ! Find the dominant component of each eigenvector

            iofset = (j - 1)*csf_count

            amax = 0.0_real64
            do i = 1, csf_count
                wa = abs(csf_mixing_coefficients(i+iofset))
                if (wa <= amax) cycle
                amax = wa
                ia = i
            end do

            ! Find the angular momentum and parity of the dominant component

            iatjpo = csf_total_j_code(ia)
            iaspar = csf_parity_code(ia)


            if (csf_mixing_coefficients(ia+iofset) >= 0.0_real64) cycle
            csf_mixing_coefficients(1+iofset:csf_count+iofset) = -csf_mixing_coefficients(1+iofset:csf_count+iofset)
        end do

        return
    end subroutine diagonalize_hamiltonian_block
end module diagonalize_hamiltonian_block_interface
