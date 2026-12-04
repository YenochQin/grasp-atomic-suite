! Return the packed Breit label at a given position in the selected type table.
module find_breit_integral_index_interface
    implicit none (type, external)

    ! Module interface
    private
    public :: find_breit_integral_index
contains

    integer function find_breit_integral_index (integral_type, table_entry_index)
        ! Module dependencies
        use breit_integral_tables, only: breit_integral_indices_1, breit_integral_indices_2, breit_integral_indices_3, &
            breit_integral_indices_4, breit_integral_indices_5, breit_integral_indices_6
        implicit none (type, external)

        ! Arguments
        integer, intent(in) :: integral_type
        integer  :: table_entry_index

        select case (integral_type)
        case (1)
            find_breit_integral_index = breit_integral_indices_1(table_entry_index)
        case (2)
            find_breit_integral_index = breit_integral_indices_2(table_entry_index)
        case (3)
            find_breit_integral_index = breit_integral_indices_3(table_entry_index)
        case (4)
            find_breit_integral_index = breit_integral_indices_4(table_entry_index)
        case (5)
            find_breit_integral_index = breit_integral_indices_5(table_entry_index)
        case (6)
            find_breit_integral_index = breit_integral_indices_6(table_entry_index)
        end select
        return
    end function find_breit_integral_index
end module find_breit_integral_index_interface
