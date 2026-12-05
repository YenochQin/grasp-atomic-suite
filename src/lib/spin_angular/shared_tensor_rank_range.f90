! Intersect the triangle bounds for two pairs of doubled angular momenta.
module shared_tensor_rank_range
    implicit none (type, external)

    ! Module interface
    private
    public :: shared_tensor_rank_bounds
contains
    ! The returned size spans consecutive doubled-rank labels. Callers apply their rank step and parity.
    integer function shared_tensor_rank_bounds(two_j_1,two_j_2,two_j_3,two_j_4,two_rank_range_size) result(min_two_rank)
        implicit none (type, external)

        ! Arguments
        integer, intent(in)  :: two_j_1, two_j_2, two_j_3, two_j_4
        integer, intent(out) :: two_rank_range_size

        ! Local declarations
        integer :: lower_two_rank
        lower_two_rank=max0(iabs(two_j_1-two_j_2),iabs(two_j_3-two_j_4))
        two_rank_range_size=min0(iabs(two_j_1+two_j_2),iabs(two_j_3+two_j_4))-lower_two_rank+1
        min_two_rank=lower_two_rank
        return
    end function shared_tensor_rank_bounds
end module shared_tensor_rank_range
