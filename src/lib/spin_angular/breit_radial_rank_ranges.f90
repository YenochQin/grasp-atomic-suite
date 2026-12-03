! Find Breit radial-order ranges and classify the direct and exchange coincidences.
module breit_radial_rank_ranges
    implicit none (type, external)

    ! Module interface
    private
    public :: breit_rank_bounds
contains
    subroutine breit_rank_bounds(integral_orbitals, two_kappas, two_j_plus_one, first_direct_nu, direct_nu_count, &
        first_exchange_nu, exchange_nu_count, direct_integral_type, exchange_integral_type)
        implicit none (type, external)

        ! Arguments
        integer, intent(out) :: first_direct_nu
        integer, intent(out) :: direct_nu_count
        integer, intent(out) :: first_exchange_nu
        integer, intent(out) :: exchange_nu_count
        integer, intent(out) :: direct_integral_type
        integer, intent(out) :: exchange_integral_type
        integer, intent(in) :: integral_orbitals(4)
        integer, intent(in) :: two_kappas(4)
        integer, intent(in) :: two_j_plus_one(4)

        ! Local declarations
        integer :: relative_kappa_sign_1, relative_kappa_sign_2, second_direct_lower_nu, second_direct_upper_nu, &
            second_exchange_lower_nu, second_exchange_upper_nu

        ! Direct pairing is (1,3),(2,4). Exchange pairing is (1,4),(2,3).
        ! A valid range lists first_nu + 2*(i-1) for i = 1..count. A type of -1 skips the pairing.
        direct_nu_count = 0
        exchange_nu_count = 0
        relative_kappa_sign_1 = 1
        if (two_kappas(1)*two_kappas(3) < 0) relative_kappa_sign_1 = -1
        relative_kappa_sign_2 = 1
        if (two_kappas(2)*two_kappas(4) < 0) relative_kappa_sign_2 = -1
        first_direct_nu = abs(two_j_plus_one(1)-two_j_plus_one(3))/2 - 1
        if (relative_kappa_sign_1 == (-1)) first_direct_nu = first_direct_nu + 1
        if (first_direct_nu == (-1)) first_direct_nu = 1
        second_direct_lower_nu = abs(two_j_plus_one(2)-two_j_plus_one(4))/2 - 1
        if (relative_kappa_sign_2 == (-1)) second_direct_lower_nu = second_direct_lower_nu + 1
        if (second_direct_lower_nu == (-1)) second_direct_lower_nu = 1

        ! Two rank ranges intersect only if their lower bounds have equal parity.
        if (mod(first_direct_nu - second_direct_lower_nu,2) /= 0) then
            direct_integral_type = -1
        else
            direct_nu_count = abs(two_j_plus_one(1)+two_j_plus_one(3))/2
            if (relative_kappa_sign_1 == (-1)) direct_nu_count = direct_nu_count + 1
            second_direct_upper_nu = abs(two_j_plus_one(2)+two_j_plus_one(4))/2
            if (relative_kappa_sign_2 == (-1)) second_direct_upper_nu = second_direct_upper_nu + 1
            first_direct_nu = max(first_direct_nu,second_direct_lower_nu)
            direct_nu_count = min(direct_nu_count,second_direct_upper_nu)
            direct_nu_count = (direct_nu_count - first_direct_nu)/2 + 1
            ! Cases 1, 2 and 3 have zero, one and two coincident direct pairs, respectively.
            direct_integral_type = 1
            if (integral_orbitals(1)==integral_orbitals(3) .and. integral_orbitals(2)/=integral_orbitals(4) .or. &
                integral_orbitals(1)/=integral_orbitals(3) .and. integral_orbitals(2)==integral_orbitals(&
                4)) direct_integral_type = 2
            if (integral_orbitals(1)==integral_orbitals(3) .and. integral_orbitals(2)==integral_orbitals(4)) &
                direct_integral_type = 3
        end if

        ! The exchange channel is unnecessary when either same-side orbital pair coincides.
        if (integral_orbitals(1)==integral_orbitals(2) .or. integral_orbitals(3)==integral_orbitals(4)) then
            exchange_integral_type = -1
            return
        end if
        relative_kappa_sign_1 = 1
        if (two_kappas(1)*two_kappas(4) < 0) relative_kappa_sign_1 = -1
        relative_kappa_sign_2 = 1
        if (two_kappas(2)*two_kappas(3) < 0) relative_kappa_sign_2 = -1
        first_exchange_nu = iabs(two_j_plus_one(1)-two_j_plus_one(4))/2 - 1
        if (relative_kappa_sign_1 == (-1)) first_exchange_nu = first_exchange_nu + 1
        if (first_exchange_nu == (-1)) first_exchange_nu = 1
        second_exchange_lower_nu = abs(two_j_plus_one(2)-two_j_plus_one(3))/2 - 1
        if (relative_kappa_sign_2 == (-1)) second_exchange_lower_nu = second_exchange_lower_nu + 1
        if (second_exchange_lower_nu == (-1)) second_exchange_lower_nu = 1
        if (mod(first_exchange_nu - second_exchange_lower_nu,2) /= 0) then
            exchange_integral_type = -1
            return
        end if
        exchange_nu_count = abs(two_j_plus_one(1)+two_j_plus_one(4))/2
        if (relative_kappa_sign_1 == (-1)) exchange_nu_count = exchange_nu_count + 1
        second_exchange_upper_nu = abs(two_j_plus_one(2)+two_j_plus_one(3))/2
        if (relative_kappa_sign_2 == (-1)) second_exchange_upper_nu = second_exchange_upper_nu + 1
        first_exchange_nu = max(first_exchange_nu,second_exchange_lower_nu)
        exchange_nu_count = min(exchange_nu_count,second_exchange_upper_nu)
        exchange_nu_count = (exchange_nu_count - first_exchange_nu)/2 + 1
        ! In the exchange path a single coincidence uses case 2. Identical bra and ket
        ! pairs in the original order use case 4, before the kernel swaps the ket labels.
        exchange_integral_type = 1
        if (integral_orbitals(1)==integral_orbitals(4) .and. integral_orbitals(2)/=integral_orbitals(3) .or. &
            integral_orbitals(1)/=integral_orbitals(4) .and. integral_orbitals(2)==integral_orbitals(3)&
            ) exchange_integral_type = 2
        if (integral_orbitals(1)==integral_orbitals(3) .and. integral_orbitals(2)==integral_orbitals(4)) &
            exchange_integral_type = 4
        return
    end subroutine breit_rank_bounds
end module breit_radial_rank_ranges
