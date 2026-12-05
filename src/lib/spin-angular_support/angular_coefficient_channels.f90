! Parallel arrays for the serial MCP sort buffer, indexed by contribution and then channel minus 30.
module angular_coefficient_channels
    ! Module dependencies
    use, intrinsic :: iso_fortran_env, only: real64
    implicit none (type, external)

    ! Module interface
    private :: real64

    ! Channel 31 carries one-electron T. Channel 32+k carries Coulomb V of rank k.
    ! The CSF column and block-local sparse position locate the contribution in channel 30.
    real(real64), allocatable :: channel_coefficients(:, :)
    integer, allocatable :: channel_csf_columns(:, :), channel_matrix_positions(:, :), channel_packed_orbital_labels(:, :)
end module angular_coefficient_channels
