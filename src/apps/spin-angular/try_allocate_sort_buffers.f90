module try_allocate_sort_buffers_interface
    use, intrinsic :: iso_fortran_env, only: real64
    use angular_coefficient_channels, only: channel_coefficients, channel_csf_columns, &
        channel_matrix_positions, channel_packed_orbital_labels
    implicit none (type, external)
    private
    public :: try_allocate_sort_buffers
contains
    subroutine try_allocate_sort_buffers(new_capacity, buffered_counts, succeeded)
        integer, intent(in) :: new_capacity, buffered_counts(:)
        logical, intent(out) :: succeeded
        integer :: status, channel, used, channels
        real(real64), allocatable :: coefficients(:,:)
        integer, allocatable :: columns(:,:), positions(:,:), labels(:,:)

        ! Keep all four old arrays available for the disk path if any allocation fails.
        channels = size(buffered_counts)
        allocate(coefficients(new_capacity,channels), columns(new_capacity,channels), &
            positions(new_capacity,channels), labels(new_capacity,channels), stat=status)
        succeeded = status == 0
        if (.not. succeeded) return

        do channel = 1, channels
            used = buffered_counts(channel)
            coefficients(:used,channel) = channel_coefficients(:used,channel)
            columns(:used,channel) = channel_csf_columns(:used,channel)
            positions(:used,channel) = channel_matrix_positions(:used,channel)
            labels(:used,channel) = channel_packed_orbital_labels(:used,channel)
        end do
        call move_alloc(coefficients, channel_coefficients)
        call move_alloc(columns, channel_csf_columns)
        call move_alloc(positions, channel_matrix_positions)
        call move_alloc(labels, channel_packed_orbital_labels)
    end subroutine try_allocate_sort_buffers
end module try_allocate_sort_buffers_interface
