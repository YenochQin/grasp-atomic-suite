module legacy_plant_settings
    implicit none (type, external)

    ! Module state
    ! Historical build parameters in order: KEYORB, NP, NW and NWP.
    integer :: legacy_library_build_parameters(4)
    logical :: legacy_library_double_precision
end module legacy_plant_settings
