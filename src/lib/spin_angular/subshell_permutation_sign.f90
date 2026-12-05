! Return (-1)**inversions for the four supplied peel positions. A repeated position adds no inversion for that pair.
module subshell_permutation_sign
    implicit none (type, external)

    ! Module interface
    private
    public :: subshell_permutation_phase
contains
    integer function subshell_permutation_phase(first_shell_position,second_shell_position,third_shell_position, &
        fourth_shell_position) result(permutation_sign)
        implicit none (type, external)

        ! Arguments
        integer, intent(in) :: first_shell_position, second_shell_position, third_shell_position, fourth_shell_position
        permutation_sign=1
        if(first_shell_position > second_shell_position)permutation_sign=-permutation_sign
        if(first_shell_position > third_shell_position)permutation_sign=-permutation_sign
        if(first_shell_position > fourth_shell_position)permutation_sign=-permutation_sign
        if(second_shell_position > third_shell_position)permutation_sign=-permutation_sign
        if(second_shell_position > fourth_shell_position)permutation_sign=-permutation_sign
        if(third_shell_position > fourth_shell_position)permutation_sign=-permutation_sign
        return
    end function subshell_permutation_phase
end module subshell_permutation_sign
