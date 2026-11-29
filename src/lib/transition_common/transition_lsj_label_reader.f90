module transition_lsj_label_reader
    implicit none (type, external)

    private
    public :: read_lsj_labels
contains

    ! LSJ label reader by G. Gaigalas (NIST, May 2011), translated by
    ! Charlotte Froese Fischer and Gediminas Gaigalas (10/05/17).
    subroutine read_lsj_labels(name, from_ci, level_count, open_status, positions, angular_momenta, parities, &
        energies, csf_labels, state_suffix, caller)
        use, intrinsic :: iso_fortran_env, only: error_unit, real64
        use array_memory_management, only: alloc
        use calculation_state_files, only: lsj_label_input_path
        implicit none (type, external)

        ! Arguments
        character(*), intent(in) :: name, state_suffix, caller
        logical, intent(in) :: from_ci
        integer, intent(in) :: level_count
        integer, intent(out) :: open_status
        integer, pointer :: positions(:), angular_momenta(:), parities(:)
        real(real64), pointer :: energies(:)
        character(*), pointer :: csf_labels(:)

        ! Local declarations
        character(:), allocatable :: label_path
        character(15) :: header
        character(len(csf_labels)) :: label
        integer :: input_unit, io_status, levels_read, position, angular_momentum, parity, next_position
        real(real64) :: energy, weight

        label_path = lsj_label_input_path(name, from_ci)
        open(newunit=input_unit, file=label_path, form="formatted", status="old", action="read", iostat=open_status)
        if (open_status /= 0) return
        read (input_unit, "(1A15)", iostat=io_status) header
        if (io_status /= 0) then
            print *, "Cannot read LSJ labels: ", label_path
            close (input_unit)
            stop
        end if

        call alloc(positions,        level_count, "Lev_POS_" // state_suffix, caller)
        call alloc(angular_momenta,  level_count, "Lev_J_" // state_suffix, caller)
        call alloc(parities,         level_count, "Lev_Par_" // state_suffix, caller)
        call alloc(energies,         level_count, "RLev_ENER_" // state_suffix, caller)
        allocate(csf_labels(level_count))
        levels_read = 0
        do
            read (input_unit, "(I3,1X,A4,5X,A1,8X,F16.9)", iostat=io_status) position, angular_momentum, parity, energy
            if (io_status /= 0) exit
            levels_read = levels_read + 1
            if (levels_read > level_count) exit
            read (input_unit, "(7X,F12.8,17X,A)") weight, label
            positions(levels_read) = position
            angular_momenta(levels_read) = angular_momentum
            parities(levels_read) = parity
            energies(levels_read) = energy
            csf_labels(levels_read) = label

            ! Skip additional composition records before the next level.
            do
                read (input_unit, "(I3)", iostat=io_status) next_position
                if (io_status /= 0) exit
                if (next_position /= 0) exit
            end do
            if (io_status /= 0) exit
            backspace input_unit
        end do
        close (input_unit)
        if (levels_read /= level_count) then
            print *, "Cannot read LSJ labels: ", label_path
            write (error_unit, "(A,I0,A,I0)") "LSJ label level count mismatch: expected ", level_count, ", read ", levels_read
            stop 1
        end if
    end subroutine read_lsj_labels
end module transition_lsj_label_reader
