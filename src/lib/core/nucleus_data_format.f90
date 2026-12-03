! Define the &isodata NAMELIST fields and validation shared by the nucleus data reader and writer.
module nucleus_data_format
    use, intrinsic :: iso_fortran_env, only: real64
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
    implicit none (type, external)

    private
    public :: nucleus_data, nucleus_data_filename, transfer_nucleus_namelist, nucleus_data_error

    character(*), parameter :: nucleus_data_filename = "nucleus.nml"

    type :: nucleus_data
        real(real64) :: nuclear_charge, nuclear_mass_number
        real(real64) :: fermi_diffuseness_fm, fermi_half_density_radius_fm
        real(real64) :: nuclear_mass_u, nuclear_spin
        real(real64) :: nuclear_magnetic_dipole_moment, nuclear_electric_quadrupole_moment
    end type nucleus_data

contains

    subroutine transfer_nucleus_namelist(file_unit, nucleus, writing, io_status, io_message)
        integer, intent(in) :: file_unit
        type(nucleus_data), intent(inout) :: nucleus
        logical, intent(in) :: writing
        integer, intent(out) :: io_status
        character(*), intent(out) :: io_message

        call transfer_fields(nucleus%nuclear_charge, nucleus%nuclear_mass_number, &
            nucleus%fermi_diffuseness_fm, nucleus%fermi_half_density_radius_fm, nucleus%nuclear_mass_u, &
            nucleus%nuclear_spin, nucleus%nuclear_magnetic_dipole_moment, nucleus%nuclear_electric_quadrupole_moment)
    contains
        subroutine transfer_fields(nuclear_charge, nuclear_mass_number, fermi_diffuseness_fm, &
                fermi_half_density_radius_fm, nuclear_mass_u, nuclear_spin, nuclear_magnetic_dipole_moment, &
                nuclear_electric_quadrupole_moment)
            real(real64), intent(inout) :: nuclear_charge, nuclear_mass_number, fermi_diffuseness_fm, &
                fermi_half_density_radius_fm, nuclear_mass_u, nuclear_spin, nuclear_magnetic_dipole_moment, &
                nuclear_electric_quadrupole_moment
            namelist /isodata/ nuclear_charge, nuclear_mass_number, fermi_diffuseness_fm, fermi_half_density_radius_fm, &
                nuclear_mass_u, nuclear_spin, nuclear_magnetic_dipole_moment, nuclear_electric_quadrupole_moment

            if (writing) then
                write (file_unit, nml=isodata, iostat=io_status, iomsg=io_message)
            else
                read (file_unit, nml=isodata, iostat=io_status, iomsg=io_message)
            end if
        end subroutine transfer_fields
    end subroutine transfer_nucleus_namelist

    function nucleus_data_error(nucleus) result(message)
        type(nucleus_data), intent(in) :: nucleus
        character(:), allocatable :: message

        message = ""
        if (.not. all(ieee_is_finite([nucleus%nuclear_charge, nucleus%nuclear_mass_number, &
            nucleus%fermi_diffuseness_fm, nucleus%fermi_half_density_radius_fm, nucleus%nuclear_mass_u, &
            nucleus%nuclear_spin, nucleus%nuclear_magnetic_dipole_moment, nucleus%nuclear_electric_quadrupole_moment]))) then
            message = "Specify finite nuclear_charge, nuclear_mass_number, nuclear_mass_u, nuclear_spin, "// &
                "nuclear_magnetic_dipole_moment and nuclear_electric_quadrupole_moment, and finite Fermi parameters."
        else if (nucleus%nuclear_charge <= 0.0_real64) then
            message = "nuclear_charge must be positive."
        else if (nucleus%nuclear_mass_number < 0.0_real64 .or. &
                nucleus%nuclear_mass_number > aint(nucleus%nuclear_mass_number)) then
            message = "nuclear_mass_number must be a nonnegative integer."
        else if (nucleus%nuclear_mass_number > 0.0_real64 .and. &
                min(nucleus%fermi_diffuseness_fm, nucleus%fermi_half_density_radius_fm) <= 0.0_real64) then
            message = "A finite nucleus requires positive fermi_diffuseness_fm and fermi_half_density_radius_fm."
        else if (nucleus%nuclear_mass_u < 0.0_real64) then
            message = "nuclear_mass_u must be nonnegative."
        else if (nucleus%nuclear_spin < 0.0_real64) then
            message = "Specify a nonnegative nuclear spin (nuclear_spin)."
        end if
    end function nucleus_data_error
end module nucleus_data_format
