! Format the subshell occupations and coupling terms of an LS configuration label.
module pack_ls_subshell_label_interface
    implicit none (type, external)

    ! Module interface
    private
    public :: pack_ls_subshell_label
contains

    ! Combine occupied shell labels, their optional occupations and the coupling terms.
    subroutine pack_ls_subshell_label(subshell_count, subshell_labels, subshell_occupations, coupling_labels, packed_label)
        !  Procedure interfaces
        use orbital_letter_to_l_interface, only: orbital_letter_to_l
        implicit none (type, external)

        ! Arguments
        integer, intent(in)            :: subshell_count
        character(len=164), intent(out) :: packed_label
        integer, intent(in)            :: subshell_occupations(*)
        character(len=3), intent(in)   :: subshell_labels(*), coupling_labels(*)

        ! Local declarations
        integer          :: previous_shell_capacity, shell_capacity, case_code_offset, write_position, shell_index, &
            field_width, shell_occupation, previous_shell_occupation, units_digit, preceding_shell_vacancies
        integer          :: l, preceding_input_occupation
        character(len=1) :: orbital_or_term_letter
        character(len=3) :: term_label
        case_code_offset = ichar("a") - ichar("A")
        packed_label = " "
        write_position = 1
        preceding_shell_vacancies = 0
        shell_capacity = 0; shell_occupation = 0; previous_shell_capacity = 0; previous_shell_occupation = 0
        do shell_index = 1, subshell_count
            ! Access the previous occupation only when a previous subshell exists.
            preceding_input_occupation = 0
            if (shell_index > 1) preceding_input_occupation = subshell_occupations(shell_index-1)
            if (subshell_occupations(shell_index) == 0) cycle
            if (subshell_labels(shell_index)(1:1) == " ") then
                packed_label(write_position:write_position+1) = subshell_labels(shell_index)(2:3)
                field_width = 2
            else
                packed_label(write_position:write_position+2) = subshell_labels(shell_index)
                field_width = 3
                if (subshell_labels(shell_index)(3:3) == " ") field_width = 2
            end if
            orbital_or_term_letter = packed_label(write_position+1:write_position+1)
            if (orbital_or_term_letter>="A" .and. orbital_or_term_letter<="Z") packed_label(write_position+1:write_position+ &
                1) = char(ichar(orbital_or_term_letter) + case_code_offset)
            if(shell_index /= 1) previous_shell_capacity = shell_capacity
            if(shell_index /= 1) previous_shell_occupation = shell_occupation
            l = orbital_letter_to_l(orbital_or_term_letter)
            shell_capacity = 4*l + 2
            write_position = write_position + field_width
            shell_occupation = subshell_occupations(shell_index)
            if (shell_occupation > 14) stop "Too many electrons"
            if(shell_index /= 1 .and. previous_shell_capacity /= previous_shell_occupation) preceding_shell_vacancies = &
                preceding_shell_vacancies + previous_shell_capacity - previous_shell_occupation
            ! Omit an occupation of one and add term labels where the occupation requires them.
            if (shell_occupation /= 1) then
                packed_label(write_position:write_position) = "("
                write_position = write_position + 1
                units_digit = shell_occupation
                if (shell_occupation > 9) then
                    packed_label(write_position:write_position) = "1"
                    write_position = write_position + 1
                    units_digit = shell_occupation - 10
                end if
                packed_label(write_position:write_position+1) = char(ichar("0") + units_digit)//")"
                write_position = write_position + 2
                if(shell_index/=1 .and. preceding_shell_vacancies<2 .and. preceding_input_occupation<=1 .and. &
                    shell_occupation==2) then
                    continue
                else if(shell_index/=1 .and. preceding_shell_vacancies==0 .and. &
                    preceding_input_occupation==previous_shell_capacity .and. shell_occupation<3  &
                    .and. subshell_count==shell_index) then
                    continue
                else if(shell_index/=1 .and. preceding_shell_vacancies==0 .and. &
                    preceding_input_occupation==previous_shell_capacity .and. l<2  &
                    .and. subshell_count==shell_index) then
                    continue
                else if(shell_index/=1 .and. preceding_shell_vacancies==0 .and. &
                    preceding_input_occupation==previous_shell_capacity .and. l==2 &
                    .and. shell_occupation > 7 .and. subshell_count==shell_index) then
                    continue
                else if(shell_index/=1 .and. preceding_shell_vacancies==0 .and. &
                    preceding_input_occupation==previous_shell_capacity .and. l==3 &
                    .and. shell_occupation > 11 .and. subshell_count==shell_index) then
                    continue
                else if (shell_occupation<(shell_capacity-1) .and. subshell_count/=1) then
                    term_label = coupling_labels(shell_index)
                    orbital_or_term_letter = term_label(2:2)
                    if (orbital_or_term_letter>="a" .and. orbital_or_term_letter<="z") term_label(2:2) = &
                        char(ichar(orbital_or_term_letter) - case_code_offset)
                    if(len_trim(term_label) == 2) then
                        packed_label(write_position:write_position+1) = trim(term_label)
                        write_position = write_position + 2
                    else if(l == 2 .and. shell_occupation < 3) then
                        packed_label(write_position:write_position+1) = term_label(1:2)
                        write_position = write_position + 2
                    else if(l == 2 .and. shell_occupation > 7) then
                        packed_label(write_position:write_position+1) = term_label(1:2)
                        write_position = write_position + 2
                    else if(l == 2 .and. shell_occupation == 3) then
                        if(term_label(1:1) == "2" .and. term_label(2:2) == "D") then
                            packed_label(write_position:write_position+2) = term_label
                            write_position = write_position + 3
                        else
                            packed_label(write_position:write_position+1) = term_label(1:2)
                            write_position = write_position + 2
                        end if
                    else if(l == 2 .and. shell_occupation == 7) then
                        if(term_label(1:1) == "2" .and. term_label(2:2) == "D") then
                            packed_label(write_position:write_position+2) = term_label
                            write_position = write_position + 3
                        else
                            packed_label(write_position:write_position+1) = term_label(1:2)
                            write_position = write_position + 2
                        end if
                    else if(l == 2 .and. shell_occupation == 4) then
                        if(term_label(1:1) == "3" .and. term_label(2:2) == "F") then
                            packed_label(write_position:write_position+2) = term_label
                            write_position = write_position + 3
                        else if(term_label(1:1) == "3" .and. term_label(2:2) == "P") then
                            packed_label(write_position:write_position+2) = term_label
                            write_position = write_position + 3
                        else if(term_label(1:1) == "1" .and. term_label(2:2) == "G") then
                            packed_label(write_position:write_position+2) = term_label
                            write_position = write_position + 3
                        else if(term_label(1:1) == "1" .and. term_label(2:2) == "D") then
                            packed_label(write_position:write_position+2) = term_label
                            write_position = write_position + 3
                        else if(term_label(1:1) == "1" .and. term_label(2:2) == "S") then
                            packed_label(write_position:write_position+2) = term_label
                            write_position = write_position + 3
                        else
                            packed_label(write_position:write_position+1) = term_label(1:2)
                            write_position = write_position + 2
                        end if
                    else if(l == 2 .and. shell_occupation == 6) then
                        if(term_label(1:1) == "3" .and. term_label(2:2) == "F") then
                            packed_label(write_position:write_position+2) = term_label
                            write_position = write_position + 3
                        else if(term_label(1:1) == "3" .and. term_label(2:2) == "P") then
                            packed_label(write_position:write_position+2) = term_label
                            write_position = write_position + 3
                        else if(term_label(1:1) == "1" .and. term_label(2:2) == "G") then
                            packed_label(write_position:write_position+2) = term_label
                            write_position = write_position + 3
                        else if(term_label(1:1) == "1" .and. term_label(2:2) == "D") then
                            packed_label(write_position:write_position+2) = term_label
                            write_position = write_position + 3
                        else if(term_label(1:1) == "1" .and. term_label(2:2) == "S") then
                            packed_label(write_position:write_position+2) = term_label
                            write_position = write_position + 3
                        else
                            packed_label(write_position:write_position+1) = term_label(1:2)
                            write_position = write_position + 2
                        end if
                    else if(l == 2 .and. shell_occupation == 5) then
                        if(term_label(1:1) == "2" .and. term_label(2:2) == "G") then
                            packed_label(write_position:write_position+2) = term_label
                            write_position = write_position + 3
                        else if(term_label(1:1) == "2" .and. term_label(2:2) == "F") then
                            packed_label(write_position:write_position+2) = term_label
                            write_position = write_position + 3
                        else if(term_label(1:1) == "2" .and. term_label(2:2) == "D") then
                            packed_label(write_position:write_position+2) = term_label
                            write_position = write_position + 3
                        else
                            packed_label(write_position:write_position+1) = term_label(1:2)
                            write_position = write_position + 2
                        end if
                    else if(l == 3 .and. shell_occupation < 3) then
                        packed_label(write_position:write_position+1) = term_label(1:2)
                        write_position = write_position + 2
                    else if(l == 3 .and. shell_occupation > 11) then
                        packed_label(write_position:write_position+1) = term_label(1:2)
                        write_position = write_position + 2
                    else if(l == 3 .and. shell_occupation == 3) then
                        if(term_label(1:1) == "2" .and. term_label(2:2) == "H") then
                            packed_label(write_position:write_position+2) = term_label
                            write_position = write_position + 3
                        else if(term_label(1:1) == "2" .and. term_label(2:2) == "G") then
                            packed_label(write_position:write_position+2) = term_label
                            write_position = write_position + 3
                        else if(term_label(1:1) == "2" .and. term_label(2:2) == "F") then
                            packed_label(write_position:write_position+2) = term_label
                            write_position = write_position + 3
                        else if(term_label(1:1) == "2" .and. term_label(2:2) == "D") then
                            packed_label(write_position:write_position+2) = term_label
                            write_position = write_position + 3
                        else
                            packed_label(write_position:write_position+1) = term_label(1:2)
                            write_position = write_position + 2
                        end if
                    else if(l == 3 .and. shell_occupation == 11) then
                        if(term_label(1:1) == "2" .and. term_label(2:2) == "H") then
                            packed_label(write_position:write_position+2) = term_label
                            write_position = write_position + 3
                        else if(term_label(1:1) == "2" .and. term_label(2:2) == "G") then
                            packed_label(write_position:write_position+2) = term_label
                            write_position = write_position + 3
                        else if(term_label(1:1) == "2" .and. term_label(2:2) == "F") then
                            packed_label(write_position:write_position+2) = term_label
                            write_position = write_position + 3
                        else if(term_label(1:1) == "2" .and. term_label(2:2) == "D") then
                            packed_label(write_position:write_position+2) = term_label
                            write_position = write_position + 3
                        else
                            packed_label(write_position:write_position+1) = term_label(1:2)
                            write_position = write_position + 2
                        end if
                    else if(l == 3 .and. shell_occupation == 4) then
                        if(term_label(1:1) == "3" .and. term_label(2:2) == "K") then
                            packed_label(write_position:write_position+2) = term_label
                            write_position = write_position + 3
                        else if(term_label(1:1) == "3" .and. term_label(2:2) == "I") then
                            packed_label(write_position:write_position+2) = term_label
                            write_position = write_position + 3
                        else if(term_label(1:1) == "3" .and. term_label(2:2) == "H") then
                            packed_label(write_position:write_position+2) = term_label
                            write_position = write_position + 3
                        else if(term_label(1:1) == "3" .and. term_label(2:2) == "G") then
                            packed_label(write_position:write_position+2) = term_label
                            write_position = write_position + 3
                        else if(term_label(1:1) == "3" .and. term_label(2:2) == "F") then
                            packed_label(write_position:write_position+2) = term_label
                            write_position = write_position + 3
                        else if(term_label(1:1) == "3" .and. term_label(2:2) == "D") then
                            packed_label(write_position:write_position+2) = term_label
                            write_position = write_position + 3
                        else if(term_label(1:1) == "3" .and. term_label(2:2) == "P") then
                            packed_label(write_position:write_position+2) = term_label
                            write_position = write_position + 3
                        else if(term_label(1:1) == "1" .and. term_label(2:2) == "L") then
                            packed_label(write_position:write_position+2) = term_label
                            write_position = write_position + 3
                        else if(term_label(1:1) == "1" .and. term_label(2:2) == "I") then
                            packed_label(write_position:write_position+2) = term_label
                            write_position = write_position + 3
                        else if(term_label(1:1) == "1" .and. term_label(2:2) == "H") then
                            packed_label(write_position:write_position+2) = term_label
                            write_position = write_position + 3
                        else if(term_label(1:1) == "1" .and. term_label(2:2) == "G") then
                            packed_label(write_position:write_position+2) = term_label
                            write_position = write_position + 3
                        else if(term_label(1:1) == "1" .and. term_label(2:2) == "D") then
                            packed_label(write_position:write_position+2) = term_label
                            write_position = write_position + 3
                        else if(term_label(1:1) == "1" .and. term_label(2:2) == "S") then
                            packed_label(write_position:write_position+2) = term_label
                            write_position = write_position + 3
                        else
                            packed_label(write_position:write_position+1) = term_label(1:2)
                            write_position = write_position + 2
                        end if
                    else if(l == 3 .and. shell_occupation == 10) then
                        if(term_label(1:1) == "3" .and. term_label(2:2) == "K") then
                            packed_label(write_position:write_position+2) = term_label
                            write_position = write_position + 3
                        else if(term_label(1:1) == "3" .and. term_label(2:2) == "I") then
                            packed_label(write_position:write_position+2) = term_label
                            write_position = write_position + 3
                        else if(term_label(1:1) == "3" .and. term_label(2:2) == "H") then
                            packed_label(write_position:write_position+2) = term_label
                            write_position = write_position + 3
                        else if(term_label(1:1) == "3" .and. term_label(2:2) == "G") then
                            packed_label(write_position:write_position+2) = term_label
                            write_position = write_position + 3
                        else if(term_label(1:1) == "3" .and. term_label(2:2) == "F") then
                            packed_label(write_position:write_position+2) = term_label
                            write_position = write_position + 3
                        else if(term_label(1:1) == "3" .and. term_label(2:2) == "D") then
                            packed_label(write_position:write_position+2) = term_label
                            write_position = write_position + 3
                        else if(term_label(1:1) == "3" .and. term_label(2:2) == "P") then
                            packed_label(write_position:write_position+2) = term_label
                            write_position = write_position + 3
                        else if(term_label(1:1) == "1" .and. term_label(2:2) == "L") then
                            packed_label(write_position:write_position+2) = term_label
                            write_position = write_position + 3
                        else if(term_label(1:1) == "1" .and. term_label(2:2) == "I") then
                            packed_label(write_position:write_position+2) = term_label
                            write_position = write_position + 3
                        else if(term_label(1:1) == "1" .and. term_label(2:2) == "H") then
                            packed_label(write_position:write_position+2) = term_label
                            write_position = write_position + 3
                        else if(term_label(1:1) == "1" .and. term_label(2:2) == "G") then
                            packed_label(write_position:write_position+2) = term_label
                            write_position = write_position + 3
                        else if(term_label(1:1) == "1" .and. term_label(2:2) == "D") then
                            packed_label(write_position:write_position+2) = term_label
                            write_position = write_position + 3
                        else if(term_label(1:1) == "1" .and. term_label(2:2) == "S") then
                            packed_label(write_position:write_position+2) = term_label
                            write_position = write_position + 3
                        else
                            packed_label(write_position:write_position+1) = term_label(1:2)
                            write_position = write_position + 2
                        end if
                    else if(l == 3 .and. shell_occupation == 5) then
                        if(term_label(1:1) == "4" .and. term_label(2:2) == "K") then
                            packed_label(write_position:write_position+2) = term_label
                            write_position = write_position + 3
                        else if(term_label(1:1) == "4" .and. term_label(2:2) == "I") then
                            packed_label(write_position:write_position+2) = term_label
                            write_position = write_position + 3
                        else if(term_label(1:1) == "4" .and. term_label(2:2) == "H") then
                            packed_label(write_position:write_position+2) = term_label
                            write_position = write_position + 3
                        else if(term_label(1:1) == "4" .and. term_label(2:2) == "G") then
                            packed_label(write_position:write_position+2) = term_label
                            write_position = write_position + 3
                        else if(term_label(1:1) == "4" .and. term_label(2:2) == "F") then
                            packed_label(write_position:write_position+2) = term_label
                            write_position = write_position + 3
                        else if(term_label(1:1) == "4" .and. term_label(2:2) == "D") then
                            packed_label(write_position:write_position+2) = term_label
                            write_position = write_position + 3
                        else if(term_label(1:1) == "4" .and. term_label(2:2) == "P") then
                            packed_label(write_position:write_position+2) = term_label
                            write_position = write_position + 3
                        else if(term_label(1:1) == "2" .and. term_label(2:2) == "M") then
                            packed_label(write_position:write_position+2) = term_label
                            write_position = write_position + 3
                        else if(term_label(1:1) == "2" .and. term_label(2:2) == "L") then
                            packed_label(write_position:write_position+2) = term_label
                            write_position = write_position + 3
                        else if(term_label(1:1) == "2" .and. term_label(2:2) == "K") then
                            packed_label(write_position:write_position+2) = term_label
                            write_position = write_position + 3
                        else if(term_label(1:1) == "2" .and. term_label(2:2) == "I") then
                            packed_label(write_position:write_position+2) = term_label
                            write_position = write_position + 3
                        else if(term_label(1:1) == "2" .and. term_label(2:2) == "H") then
                            packed_label(write_position:write_position+2) = term_label
                            write_position = write_position + 3
                        else if(term_label(1:1) == "2" .and. term_label(2:2) == "G") then
                            packed_label(write_position:write_position+2) = term_label
                            write_position = write_position + 3
                        else if(term_label(1:1) == "2" .and. term_label(2:2) == "F") then
                            packed_label(write_position:write_position+2) = term_label
                            write_position = write_position + 3
                        else if(term_label(1:1) == "2" .and. term_label(2:2) == "D") then
                            packed_label(write_position:write_position+2) = term_label
                            write_position = write_position + 3
                        else if(term_label(1:1) == "2" .and. term_label(2:2) == "P") then
                            packed_label(write_position:write_position+2) = term_label
                            write_position = write_position + 3
                        else
                            packed_label(write_position:write_position+1) = term_label(1:2)
                            write_position = write_position + 2
                        end if
                    else if(l == 3 .and. shell_occupation == 9) then
                        if(term_label(1:1) == "4" .and. term_label(2:2) == "K") then
                            packed_label(write_position:write_position+2) = term_label
                            write_position = write_position + 3
                        else if(term_label(1:1) == "4" .and. term_label(2:2) == "I") then
                            packed_label(write_position:write_position+2) = term_label
                            write_position = write_position + 3
                        else if(term_label(1:1) == "4" .and. term_label(2:2) == "H") then
                            packed_label(write_position:write_position+2) = term_label
                            write_position = write_position + 3
                        else if(term_label(1:1) == "4" .and. term_label(2:2) == "G") then
                            packed_label(write_position:write_position+2) = term_label
                            write_position = write_position + 3
                        else if(term_label(1:1) == "4" .and. term_label(2:2) == "F") then
                            packed_label(write_position:write_position+2) = term_label
                            write_position = write_position + 3
                        else if(term_label(1:1) == "4" .and. term_label(2:2) == "D") then
                            packed_label(write_position:write_position+2) = term_label
                            write_position = write_position + 3
                        else if(term_label(1:1) == "4" .and. term_label(2:2) == "P") then
                            packed_label(write_position:write_position+2) = term_label
                            write_position = write_position + 3
                        else if(term_label(1:1) == "2" .and. term_label(2:2) == "M") then
                            packed_label(write_position:write_position+2) = term_label
                            write_position = write_position + 3
                        else if(term_label(1:1) == "2" .and. term_label(2:2) == "L") then
                            packed_label(write_position:write_position+2) = term_label
                            write_position = write_position + 3
                        else if(term_label(1:1) == "2" .and. term_label(2:2) == "K") then
                            packed_label(write_position:write_position+2) = term_label
                            write_position = write_position + 3
                        else if(term_label(1:1) == "2" .and. term_label(2:2) == "I") then
                            packed_label(write_position:write_position+2) = term_label
                            write_position = write_position + 3
                        else if(term_label(1:1) == "2" .and. term_label(2:2) == "H") then
                            packed_label(write_position:write_position+2) = term_label
                            write_position = write_position + 3
                        else if(term_label(1:1) == "2" .and. term_label(2:2) == "G") then
                            packed_label(write_position:write_position+2) = term_label
                            write_position = write_position + 3
                        else if(term_label(1:1) == "2" .and. term_label(2:2) == "F") then
                            packed_label(write_position:write_position+2) = term_label
                            write_position = write_position + 3
                        else if(term_label(1:1) == "2" .and. term_label(2:2) == "D") then
                            packed_label(write_position:write_position+2) = term_label
                            write_position = write_position + 3
                        else if(term_label(1:1) == "2" .and. term_label(2:2) == "P") then
                            packed_label(write_position:write_position+2) = term_label
                            write_position = write_position + 3
                        else
                            packed_label(write_position:write_position+1) = term_label(1:2)
                            write_position = write_position + 2
                        end if
                    else
                        packed_label(write_position:write_position+2) = term_label
                        write_position = write_position + 3
                    end if
                end if
            end if
            ! Append the intermediate resultant or a separator for the next shell.
            if(shell_index/=1 .and. preceding_input_occupation==previous_shell_capacity .and. shell_occupation==1 .and. &
                subshell_count/=shell_index .and.      &
                preceding_shell_vacancies<2) then
                continue
            else if(shell_index/=1 .and. preceding_input_occupation==previous_shell_capacity .and. &
                shell_occupation==shell_capacity-1 .and.       &
                subshell_count/=shell_index .and. preceding_shell_vacancies<2) then
                continue
            else if(shell_index/=1 .and. preceding_input_occupation==previous_shell_capacity .and. &
                preceding_shell_vacancies==0 .and.        &
                subshell_count/=shell_index) then
                continue
            else if (shell_index/=1 .and. shell_occupation/=shell_capacity .or. subshell_count==shell_index) then
                term_label = coupling_labels(subshell_count+shell_index-1)
                orbital_or_term_letter = term_label(2:2)
                if (orbital_or_term_letter>="a" .and. orbital_or_term_letter<="z") term_label(2:2)= &
                    char(ichar(orbital_or_term_letter)-case_code_offset)
                field_width = 2
                if (subshell_count == 1) field_width = 3
                packed_label(write_position:write_position+field_width) = "_"//term_label(1:field_width)
                write_position = write_position + field_width + 1
            end if
            if (shell_index == subshell_count) cycle
            packed_label(write_position:write_position) = "."
            write_position = write_position + 1
        end do
        return
    end subroutine pack_ls_subshell_label
end module pack_ls_subshell_label_interface
