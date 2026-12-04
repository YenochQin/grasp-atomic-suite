! Propagate CSF descriptor failures across MPI ranks.
module mpi_csf_collectives
    ! Module dependencies
    use mpi_f08
    implicit none (type, external)

    ! Module interface
    private
    public :: require_collective_success
contains
    subroutine require_collective_success(status)
        ! Arguments
        integer, intent(in) :: status

        ! Local declarations
        integer :: rank_failed, any_rank_failed, mpi_return_code
        ! Reduce failure flags so every rank takes the same error path.
        rank_failed=merge(1,0,status /= 0)
        call MPI_Allreduce(rank_failed,any_rank_failed,1,MPI_INTEGER,MPI_MAX,MPI_COMM_WORLD,mpi_return_code)
        if (any_rank_failed /= 0 .or. mpi_return_code /= MPI_SUCCESS) then
            call MPI_Abort(MPI_COMM_WORLD,1,mpi_return_code)
            error stop "Descriptor collective failed"
        end if
    end subroutine require_collective_success
end module mpi_csf_collectives
