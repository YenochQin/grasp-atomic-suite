module mcp_generation_options
    use iso_fortran_env, only: real64
    implicit none (type, external)

    ! Module state
    real(real64), parameter :: angular_coefficient_cutoff = 1.0e-10_real64
    integer :: max_coulomb_multipole_rank
    logical :: diagonal_only, use_first_order_restriction
    ! File suffixes index the output and per-block temporary connections.
    integer, allocatable :: mcp_output_units(:), mcp_temporary_units(:)
end module mcp_generation_options
