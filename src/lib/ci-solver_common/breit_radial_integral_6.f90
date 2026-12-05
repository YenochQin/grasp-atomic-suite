! Look up or calculate a type-6 transverse Breit radial integral.
module breit_radial_integral_6_interface
    implicit none (type, external)

    ! Module interface
    private
    public :: breit_radial_integral_6
contains

    ! Pack the radial order and orbital quartet in base orbital_count + 1. Insert cache misses in sorted order.
    subroutine breit_radial_integral_6 (orbital_a,orbital_b,orbital_c,orbital_d,radial_integral_order,radial_integral_value)
        ! Module dependencies
        use, intrinsic :: iso_fortran_env, only: real64
        use radial_integral_cache, only: grow_radial_integral_cache
        use breit_integral_tables, only: breit_integral_capacities, breit_integral_counts, breit_integral_indices_6, &
            breit_integral_values_6, first_breit_integral_lookup
        use orbital_csf_basis, only: orbital_count

        ! Procedure interfaces
        use lookup_breit_radial_integral_interface, only: lookup_breit_radial_integral
        implicit none (type, external)

        ! Arguments
        integer, intent(in) :: orbital_a, orbital_b, orbital_c, orbital_d, radial_integral_order
        real(real64), intent(out) :: radial_integral_value

        ! Local declarations
        integer :: storage_status
        logical :: found
        integer :: packing_radix, packed_integral_index, table_position, search_upper_index, search_lower_index, &
            & search_midpoint_index, new_integral_capacity, shifted_entry_index

        packing_radix = orbital_count + 1
        packed_integral_index = &
            & (((radial_integral_order*packing_radix+orbital_a)*packing_radix+orbital_b) &
            & *packing_radix+orbital_c)*packing_radix+orbital_d
        if (.not. first_breit_integral_lookup(6)) then
            if (packed_integral_index > breit_integral_indices_6(breit_integral_counts(6))) then
                found = .false.
                table_position = breit_integral_counts(6)
            else if (packed_integral_index < breit_integral_indices_6(1)) then
                found = .false.
                table_position = 0
            else
                ! Search the sorted labels for the requested integral.
                search_upper_index = breit_integral_counts(6)
                search_lower_index = 1
                do while (search_upper_index-search_lower_index > 1)
                    search_midpoint_index = (search_upper_index+search_lower_index)/2
                    if (breit_integral_indices_6(search_midpoint_index) > packed_integral_index) then
                        search_upper_index = search_midpoint_index
                    else
                        search_lower_index = search_midpoint_index
                    end if
                end do
                if (packed_integral_index == breit_integral_indices_6(search_upper_index)) then
                    found = .true.
                    table_position = search_upper_index
                else if (packed_integral_index == breit_integral_indices_6(search_lower_index)) then
                    found = .true.
                    table_position = search_lower_index
                else
                    found = .false.
                    table_position = search_lower_index
                end if

            end if
            if (found) then
                radial_integral_value = breit_integral_values_6(table_position)
            else
                radial_integral_value = lookup_breit_radial_integral (6,orbital_a,orbital_b,orbital_c,orbital_d, &
                    & radial_integral_order)
                breit_integral_counts(6) = breit_integral_counts(6)+1
                ! Grow the table by half its current capacity when another pair will not fit.
                if (breit_integral_counts(6) > breit_integral_capacities(6)) then
                    new_integral_capacity = breit_integral_capacities(6)+breit_integral_capacities(6)/2
                    call grow_radial_integral_cache(breit_integral_indices_6, breit_integral_values_6, &
                        breit_integral_counts(6)-1, new_integral_capacity)
                    breit_integral_capacities(6)= new_integral_capacity
                end if
                do shifted_entry_index = breit_integral_counts(6),table_position+2,-1
                    breit_integral_indices_6(shifted_entry_index) = breit_integral_indices_6(shifted_entry_index-1)
                    breit_integral_values_6(shifted_entry_index) = breit_integral_values_6(shifted_entry_index-1)
                end do
                breit_integral_indices_6(table_position+1) = packed_integral_index
                breit_integral_values_6(table_position+1) = radial_integral_value
            end if
        else
            ! Initialize the table on the first request of this type.
            first_breit_integral_lookup(6) = .false.
            breit_integral_capacities(6) = 10000
            radial_integral_value = lookup_breit_radial_integral (6,orbital_a,orbital_b,orbital_c,orbital_d,radial_integral_order)
            breit_integral_counts(6) = 1
            allocate(breit_integral_indices_6(breit_integral_capacities(6)), stat=storage_status)
            if (storage_status /= 0) error stop "breit_radial_integral_6: cannot allocate breit_integral_indices_6"
            allocate(breit_integral_values_6(breit_integral_capacities(6)), stat=storage_status)
            if (storage_status /= 0) error stop "breit_radial_integral_6: cannot allocate breit_integral_values_6"

            breit_integral_indices_6(1) = packed_integral_index
            breit_integral_values_6(1) = radial_integral_value
        end if
        return
    end subroutine breit_radial_integral_6
end module breit_radial_integral_6_interface
