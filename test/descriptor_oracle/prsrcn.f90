! Read peel-shell occupations in the historical CSF text oracle.
module prsrcn_i
    implicit none (type, external)
    private
    public :: prsrcn
contains
    subroutine prsrcn(record, ncore, ioccs, ierr)
        use orbital_csf_basis, only: max_orbitals, orbital_count, orbital_principal_n, orbital_symmetry_labels, orbital_two_j
        character(len=256), intent(in) :: record
        integer, intent(in) :: ncore
        integer, intent(out) :: ioccs(max_orbitals), ierr
        integer :: cursor, opening, closing, label_end, symbol_start, shell, n, occupation, status
        character(len=2) :: symbol
        character(len=len(record)) :: field

        ioccs(ncore+1:orbital_count) = 0
        ierr = 0
        cursor = 1
        do while (cursor <= len_trim(record))
            if (record(cursor:cursor) == " ") then
                cursor = cursor+1
                cycle
            end if
            ierr = 1
            opening = scan(record(cursor:), "()") + cursor-1
            if (opening < cursor+2) return
            if (record(opening:opening) /= "(") return
            label_end = cursor-1+len_trim(record(cursor:opening-1))
            symbol_start = label_end
            if (record(label_end:label_end) == "-") symbol_start = symbol_start-1
            if (symbol_start <= cursor) return
            symbol = record(symbol_start:label_end)
            field = record(cursor:symbol_start-1)
            if (len_trim(field)>3 .or. verify(trim(field),"0123456789")/=0) return
            read(field, *, iostat=status) n
            if (status /= 0) return
            do shell = ncore+1, orbital_count
                if (orbital_principal_n(shell)==n .and. orbital_symmetry_labels(shell)==symbol) exit
            end do
            if (shell > orbital_count) then
                ierr = 2
                return
            end if
            ierr = 3
            closing = scan(record(opening+1:), "()") + opening
            if (closing <= opening+1) return
            if (record(closing:closing) /= ")") return
            field = adjustl(record(opening+1:closing-1))
            if (len_trim(field)==0 .or. len_trim(field)>3 .or. verify(trim(field),"0123456789+-")/=0) return
            read(field, *, iostat=status) occupation
            if (status /= 0) return
            if (orbital_two_j(shell) <= 7) then
                if (occupation < 0 .or. occupation > orbital_two_j(shell)+1) then
                    ierr = 4
                    return
                end if
            else if (occupation < 0 .or. occupation > 2) then
                ierr = 5
                return
            end if
            ioccs(shell) = occupation
            cursor = closing+1
            ierr = 0
        end do
    end subroutine prsrcn
end module prsrcn_i
