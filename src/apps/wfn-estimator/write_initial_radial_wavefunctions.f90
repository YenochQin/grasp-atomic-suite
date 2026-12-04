! Write the initial radial orbital estimates in the Suite wavefunction format.
module write_initial_radial_wavefunctions_interface
    implicit none (type, external)

    ! Module interface
    private
    public :: write_initial_radial_wavefunctions
contains

    subroutine write_initial_radial_wavefunctions(initial_wavefunction_path)
        ! Module dependencies
        use radial_wavefunction_format, only: write_radial_orbitals
        use radial_wavefunctions, only: radial_large_components, radial_small_components
        implicit none (type, external)

        ! Arguments
        character(len=*), intent(in) :: initial_wavefunction_path

        ! Local declarations
        integer :: wavefunction_output_unit, open_status

        open(newunit=wavefunction_output_unit, file=initial_wavefunction_path, status="replace", form="unformatted", &
            access="stream", action="write", iostat=open_status)
        if (open_status /= 0) error stop "Cannot create initial radial wavefunction: "//trim(initial_wavefunction_path)
        call write_radial_orbitals(wavefunction_output_unit)

        close(wavefunction_output_unit)
        if (associated(radial_large_components)) then
            deallocate(radial_large_components)
        else
            write(*,'(a)') "write_initial_radial_wavefunctions: radial_large_components is not allocated"
        end if
        if (associated(radial_small_components)) then
            deallocate(radial_small_components)
        else
            write(*,'(a)') "write_initial_radial_wavefunctions: radial_small_components is not allocated"
        end if
        return
    end subroutine write_initial_radial_wavefunctions
end module write_initial_radial_wavefunctions_interface
