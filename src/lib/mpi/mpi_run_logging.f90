! Summarize MPI rank information and report block-local progress.
module mpi_run_logging
    use, intrinsic :: iso_fortran_env, only: output_unit
    use csf_progress, only: csf_progress_reporter
    implicit none (type, external)

    private
    public :: report_mpi_rank_values, csf_progress_reporter
contains

    ! All ranks supply a string of the same declared length. Rank 0 groups equal values in first-rank order.
    subroutine report_mpi_rank_values (rank, process_count, label, local_value, as_hosts)
        use mpi_f08, only: mpi_character, mpi_comm_world, mpi_gather

        integer, intent(in) :: rank, process_count
        character(len=*), intent(in) :: label, local_value
        logical, intent(in) :: as_hosts

        character(len=len(local_value)), allocatable :: gathered_rank_values(:)
        integer, allocatable :: rank_groups(:), group_sizes(:)
        integer :: rank_position, first_group_rank_position, group_count, mpi_return_code

        allocate (gathered_rank_values(merge(process_count, 1, rank == 0)))
        call mpi_gather (local_value, len(local_value), mpi_character, gathered_rank_values, len(local_value), &
            mpi_character, 0, mpi_comm_world, mpi_return_code)
        if (rank /= 0) return

        allocate (rank_groups(process_count), group_sizes(process_count))
        group_sizes = 0
        do rank_position = 1, process_count
            first_group_rank_position = findloc (gathered_rank_values(:rank_position), gathered_rank_values(rank_position), dim=1)
            rank_groups(rank_position) = first_group_rank_position
            group_sizes(first_group_rank_position) = group_sizes(first_group_rank_position) + 1
        end do
        group_count = count(group_sizes > 0)

        if (as_hosts) then
            write (output_unit, "(2a,i0,a,i0)") label, " hosts=", group_count, ", MPI ranks=", process_count
        else if (group_count == 1) then
            write (output_unit, "(3a)") label, " ", trim(gathered_rank_values(1))
            return
        else
            write (output_unit, "(a)") label
        end if

        do first_group_rank_position = 1, process_count
            if (group_sizes(first_group_rank_position) == 0) cycle
            if (as_hosts) then
                write (output_unit, "(3a,i0)") "  ", trim(gathered_rank_values(first_group_rank_position)), ": ranks=", &
                    group_sizes(first_group_rank_position)
            else
                write (output_unit, "(3a)", advance="no") "  ", trim(gathered_rank_values(first_group_rank_position)), " (ranks "
                call write_rank_ranges (pack([(rank_position - 1, rank_position = 1, process_count)], &
                    rank_groups == first_group_rank_position))
            end if
        end do
    end subroutine report_mpi_rank_values

    ! Write ascending, zero-based ranks as comma-separated single ranks and contiguous ranges.
    subroutine write_rank_ranges (ranks)
        integer, intent(in) :: ranks(:)

        integer :: range_start_index, range_end_index

        range_start_index = 1
        do range_end_index = 1, size(ranks)
            if (range_end_index < size(ranks)) then
                if (ranks(range_end_index + 1) == ranks(range_end_index) + 1) cycle
            end if

            if (range_start_index > 1) write (output_unit, "(a)", advance="no") ","
            write (output_unit, "(i0)", advance="no") ranks(range_start_index)
            if (range_end_index > range_start_index) write (output_unit, "(a,i0)", advance="no") "-", ranks(range_end_index)
            range_start_index = range_end_index + 1
        end do
        write (output_unit, "(a)") ")"
    end subroutine write_rank_ranges
end module mpi_run_logging
