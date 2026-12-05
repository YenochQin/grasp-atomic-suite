module mcp_generation_options
    use iso_fortran_env, only: real64
    implicit none (type, external)

    ! T and Coulomb V contributions must exceed this magnitude to be written.
    real(real64), parameter :: angular_coefficient_cutoff = 1.0e-10_real64
    integer :: max_coulomb_multipole_rank
    logical :: diagonal_only, use_first_order_restriction
    ! Logical channels index the output and temporary unit arrays. Use 30 for the sparsity
    ! structure, 31 for T and 32+k for V of rank k. MPI combines them into one shard per rank.
    integer, allocatable :: mcp_output_units(:), mcp_temporary_units(:)
end module mcp_generation_options
