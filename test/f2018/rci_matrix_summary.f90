! Exercise the serial summary writer at the Zn I AS6 matrix dimensions.
program rci_matrix_summary
    use iso_fortran_env, only: int64, real64
    use assemble_ci_matrix_from_restart_interface, only: assemble_ci_matrix_from_restart
    use calculation_file_units, only: summary_output_unit
    use sparse_hamiltonian_storage, only: block_assembly_csf_count, block_stored_element_count
    use eigenstate_expansions, only: hamiltonian_energy_shift
    implicit none (type, external)

    integer(int64) :: count, reported_count
    integer :: status
    real(real64) :: density
    character(160) :: line

    block_assembly_csf_count = 158236
    block_stored_element_count = 422373744_int64
    hamiltonian_energy_shift = 0.0_real64
    open(newunit=summary_output_unit, status="scratch", form="formatted")
    call assemble_ci_matrix_from_restart(0, count, 0.0_real64)
    rewind(summary_output_unit)
    read(summary_output_unit, "(a)") line
    read(summary_output_unit, "(a)") line
    read(line(index(line, ":")+1:), *, iostat=status) reported_count
    if (status /= 0) error stop "Unreadable RCI matrix count"
    if (reported_count /= block_stored_element_count .or. count /= reported_count) error stop "Wrong RCI matrix count"
    read(summary_output_unit, "(a)") line
    read(line(index(line, ":")+1:), *) density
    if (.not. (abs(density - 0.033737552425422854_real64) <= 1.e-15_real64)) error stop "Wrong RCI matrix density"
    close(summary_output_unit)
end program rci_matrix_summary
