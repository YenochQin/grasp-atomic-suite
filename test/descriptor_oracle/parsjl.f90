! Historical CSF text oracle. Quantum numbers are integers or numerators over 2.
module parsjl_i
    implicit none (type, external)
    private
    public :: parsjl
contains
    subroutine parsjl(mode, ncore, record, loc, jx, njx, ierr)
        use orbital_csf_basis, only: orbital_count
        integer, intent(in) :: mode, ncore, loc
        character(len=256), intent(in) :: record
        integer, intent(out) :: jx(*), njx, ierr
        character(*), parameter :: separators = " ,;"
        integer :: first, last, slash, start, value, denominator, status, limit

        njx = 0
        ierr = 0
        if (loc < 0 .or. loc > len(record)) then
            ierr = 1
            return
        end if
        limit = orbital_count - ncore
        if (mode == 1) limit = 2*limit
        first = 1
        do while (first <= loc)
            if (index(separators,record(first:first)) /= 0) then
                first = first + 1
                cycle
            end if
            last = scan(record(first:loc), separators)
            if (last == 0) last = loc-first+2
            last = first+last-2
            if (njx >= limit) then
                ierr = 1
                return
            end if
            slash = index(record(first:last), "/")
            start = last+1
            if (slash > 0) start = first+slash-1
            call decode_integer(record(first:start-1), value, status)
            if (status /= 0 .or. value < 0) then
                ierr = merge(4,2,slash /= 0)
                return
            end if
            if (slash /= 0) then
                call decode_integer(record(start+1:last), denominator, status)
                if (status /= 0 .or. denominator /= 2) then
                    ierr = 3
                    return
                end if
            else
                if (value > shiftr(huge(value),1)) then
                    ierr = 2
                    return
                end if
                value = 2*value
            end if
            njx = njx+1
            jx(njx) = value
            first = last+1
        end do
    end subroutine parsjl

    subroutine decode_integer(token, value, status)
        character(*), intent(in) :: token
        integer, intent(out) :: value, status
        integer :: first

        value = 0
        status = 1
        first = 1
        if (len(token) == 0) return
        if (index("+-",token(1:1)) /= 0) first = 2
        if (first > len(token)) return
        if (verify(token(first:),"0123456789") /= 0) return
        read(token, *, iostat=status) value
        if (status /= 0) value = 0
    end subroutine decode_integer
end module parsjl_i
