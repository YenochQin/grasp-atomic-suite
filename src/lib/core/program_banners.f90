! UTF-8 program titles for the Suite's command-line output.
! Keep each artwork row intact so the source shows the alignment.
module program_banners
    implicit none (type, external)
    private

    type, public :: startup_description
        character(len=64) :: title
        character(len=128) :: inputs(8)
    end type startup_description

    character(*), parameter :: nuclear_input = "Nuclear data      nucleus.nml"
    character(*), parameter :: descriptor_input = "CSF descriptor    <state>_desc.parquet"
    character(*), parameter :: header_input = "CSF header        <state>_header.toml"
    character(*), parameter :: orbital_input = "Radial orbitals   <state>.wfn"
    character(*), parameter :: mixing_input = "Mixing            <state>.mix or <state>.cimix"
    character(*), parameter :: initial_orbitals = "Initial orbitals  <state>.initial.wfn"
    character(*), parameter :: pair_descriptors = "CSF descriptors   <initial>_desc.parquet and <final>_desc.parquet"
    character(*), parameter :: pair_headers = "CSF headers       <initial>_header.toml and <final>_header.toml"
    character(*), parameter :: pair_orbitals = "Radial orbitals   <initial>.wfn and <final>.wfn"
    character(*), parameter :: pair_mixing = "Mixing            <initial> and <final> .mix or .cimix files"
    character(*), parameter :: lsj_input = "Level labels      Matching .lsj.labels files (optional)"
    character(*), parameter :: biorthogonal_input = "Biorthogonal data biorth/<initial>/<final>/<mcdhf|ci>/" // &
        " (different states: manifest, radial orbitals and mixing files)"

    type(startup_description), parameter, public :: nucleus_startup = startup_description( &
        "Nuclear parameters for atomic structure calculations", [character(128) :: &
        "Input source      stdin (nuclear parameters)", "", "", "", "", "", "", ""])
    type(startup_description), parameter, public :: wfn_estimator_startup = startup_description( &
        "Initial radial orbitals for MCDHF", [character(128) :: nuclear_input, header_input, &
        "Radial orbitals   Existing wavefunction file (when reused)", "", "", "", "", ""])
    type(startup_description), parameter, public :: spin_angular_startup = startup_description( &
        "Spin–angular coefficients for MCDHF", [character(128) :: descriptor_input, header_input, &
        "LBL prefix data   Directory from --lbl-reuse (optional)", "", "", "", "", ""])
    type(startup_description), parameter, public :: mcdhf_startup = startup_description( &
        "Multiconfiguration Dirac–Hartree–Fock", [character(128) :: nuclear_input, descriptor_input, &
        header_input, initial_orbitals, "Angular data      spin-angular.NN", "", "", ""])
    type(startup_description), parameter, public :: mcdhf_mpi_startup = startup_description( &
        mcdhf_startup%title, [character(128) :: nuclear_input, descriptor_input, header_input, &
        initial_orbitals, "Angular data      <scratch>/mpi_<rank>.spin-angular-index", "", "", ""])
    type(startup_description), parameter, public :: ci_solver_startup = startup_description( &
        "Relativistic configuration interaction", [character(128) :: nuclear_input, descriptor_input, &
        header_input, orbital_input, "Restart state     <state>.rci.restart (restart only)", "", "", ""])
    type(startup_description), parameter, public :: ci_solver_mpi_startup = startup_description( &
        ci_solver_startup%title, [character(128) :: nuclear_input, descriptor_input, header_input, &
        orbital_input, "Restart state     <state>.rci.rank<rank>.restart (restart only)", "", "", ""])
    type(startup_description), parameter, public :: biorthtransform_startup = startup_description( &
        "Biorthogonal orbital sets", [character(128) :: nuclear_input, pair_descriptors, pair_headers, &
        pair_orbitals, pair_mixing, "Angular cache     <state>.biorth.angular.cache (when reused)", "", ""])
    type(startup_description), parameter, public :: transition_startup = startup_description( &
        "Radiative transition rates and line strengths", [character(128) :: nuclear_input, pair_descriptors, &
        pair_headers, pair_orbitals, pair_mixing, biorthogonal_input, lsj_input, &
        "Angular cache     Matching transition angular files (when reused)"])
    type(startup_description), parameter, public :: transition_phase_startup = startup_description( &
        "Signed radiative transition matrix elements", transition_startup%inputs)
    type(startup_description), parameter, public :: g_factor_startup = startup_description( &
        "Landé g factors for atomic levels", [character(128) :: nuclear_input, descriptor_input, header_input, &
        orbital_input, mixing_input, "", "", ""])
    type(startup_description), parameter, public :: hyperfine_startup = startup_description( &
        "Relativistic hyperfine structure", g_factor_startup%inputs)
    type(startup_description), parameter, public :: rdensity_startup = startup_description( &
        "Radial electron densities and natural orbitals", g_factor_startup%inputs)
    type(startup_description), parameter, public :: isotope_startup = startup_description( &
        "Mass and field shift factors for atomic levels", [character(128) :: nuclear_input, descriptor_input, &
        header_input, orbital_input, mixing_input, &
        "Angular cache     Matching isotope angular files (when reused)", "", ""])
    type(startup_description), parameter, public :: isotope_line_shift_startup = startup_description( &
        "Isotope shifts of spectral lines", [character(128) :: nuclear_input, &
        "Shift reports     <lower> and <upper> .mcdhf.isotope-shift or .ci.isotope-shift files", lsj_input, "", &
        "", "", "", ""])
    type(startup_description), parameter, public :: jj2lsj_startup = startup_description( &
        "jj-to-LSJ coupling transformation and level labels", [character(128) :: nuclear_input, &
        descriptor_input, header_input, mixing_input, "", "", "", ""])
    type(startup_description), parameter, public :: energy_levels_startup = startup_description( &
        "Atomic energy levels and level intervals", [character(128) :: mixing_input, lsj_input, "", "", "", "", &
        "", ""])

    public :: angular_startup_files, estimator_startup_files

    ! Reserve space for 80 columns of three-byte UTF-8 artwork.
    integer, parameter :: compact_banner_row_bytes = 3*80

    character(len=*), parameter, public :: nucleus_banner(*) = [ &
        character(len=182) :: &
        "    ███╗   ██╗██╗   ██╗ ██████╗██╗     ███████╗██╗   ██╗███████╗", &
        "    ████╗  ██║██║   ██║██╔════╝██║     ██╔════╝██║   ██║██╔════╝", &
        "    ██╔██╗ ██║██║   ██║██║     ██║     █████╗  ██║   ██║███████╗", &
        "    ██║╚██╗██║██║   ██║██║     ██║     ██╔══╝  ██║   ██║╚════██║", &
        "    ██║ ╚████║╚██████╔╝╚██████╗███████╗███████╗╚██████╔╝███████║", &
        "    ╚═╝  ╚═══╝ ╚═════╝  ╚═════╝╚══════╝╚══════╝ ╚═════╝ ╚══════╝" &
    ]

    character(len=*), parameter, public :: wfn_estimator_banner(*) = [ &
        character(len=compact_banner_row_bytes) :: &
        "    ██╗    ██╗███████╗███╗   ██╗        ███████╗", &
        "    ██║    ██║██╔════╝████╗  ██║        ██╔════╝", &
        "    ██║ █╗ ██║█████╗  ██╔██╗ ██║ █████╗ █████╗", &
        "    ██║███╗██║██╔══╝  ██║╚██╗██║ ╚════╝ ██╔══╝", &
        "    ╚███╔███╔╝██║     ██║ ╚████║        ███████╗", &
        "     ╚══╝╚══╝ ╚═╝     ╚═╝  ╚═══╝        ╚══════╝" &
    ]

    character(len=*), parameter, public :: spin_angular_banner(*) = [ &
        character(len=compact_banner_row_bytes) :: &
        "     █████╗ ███╗   ██╗ ██████╗ ██╗   ██╗██╗      █████╗ ██████╗", &
        "    ██╔══██╗████╗  ██║██╔════╝ ██║   ██║██║     ██╔══██╗██╔══██╗", &
        "    ███████║██╔██╗ ██║██║  ███╗██║   ██║██║     ███████║██████╔╝", &
        "    ██╔══██║██║╚██╗██║██║   ██║██║   ██║██║     ██╔══██║██╔══██╗", &
        "    ██║  ██║██║ ╚████║╚██████╔╝╚██████╔╝███████╗██║  ██║██║  ██║", &
        "    ╚═╝  ╚═╝╚═╝  ╚═══╝ ╚═════╝  ╚═════╝ ╚══════╝╚═╝  ╚═╝╚═╝  ╚═╝" &
    ]

    ! Reserve space for 80 columns of three-byte UTF-8 glyphs per row.
    character(len=*), parameter, public :: mcdhf_banner(*) = [ &
        character(len=3*80) :: &
        "    ███╗   ███╗    ██████╗   ██████╗    ██╗  ██╗   ███████╗", &
        "    ████╗ ████║   ██╔════╝   ██╔══██╗   ██║  ██║   ██╔════╝", &
        "    ██╔████╔██║   ██║        ██║  ██║   ███████║   █████╗", &
        "    ██║╚██╔╝██║   ██║        ██║  ██║   ██╔══██║   ██╔══╝", &
        "    ██║ ╚═╝ ██║   ╚██████╗   ██████╔╝   ██║  ██║   ██║", &
        "    ╚═╝     ╚═╝    ╚═════╝   ╚═════╝    ╚═╝  ╚═╝   ╚═╝" &
    ]

    character(len=*), parameter, public :: ci_solver_banner(*) = [ &
        character(len=compact_banner_row_bytes) :: &
        "         ██████╗        ██╗", &
        "        ██╔════╝        ██║", &
        "        ██║             ██║", &
        "        ██║             ██║", &
        "        ╚██████╗        ██║", &
        "         ╚═════╝        ╚═╝" &
    ]

    character(len=*), parameter, public :: hyperfine_banner(*) = [ &
        character(len=204) :: &
        "    ██╗  ██╗██╗   ██╗██████╗ ███████╗██████╗ ███████╗██╗███╗   ██╗███████╗", &
        "    ██║  ██║╚██╗ ██╔╝██╔══██╗██╔════╝██╔══██╗██╔════╝██║████╗  ██║██╔════╝", &
        "    ███████║ ╚████╔╝ ██████╔╝█████╗  ██████╔╝█████╗  ██║██╔██╗ ██║█████╗", &
        "    ██╔══██║  ╚██╔╝  ██╔═══╝ ██╔══╝  ██╔══██╗██╔══╝  ██║██║╚██╗██║██╔══╝", &
        "    ██║  ██║   ██║   ██║     ███████╗██║  ██║██║     ██║██║ ╚████║███████╗", &
        "    ╚═╝  ╚═╝   ╚═╝   ╚═╝     ╚══════╝╚═╝  ╚═╝╚═╝     ╚═╝╚═╝  ╚═══╝╚══════╝" &
    ]

    character(len=*), parameter, public :: isotope_shift_banner(*) = [ &
        character(len=compact_banner_row_bytes) :: &
        "    ██╗███████╗ ██████╗ ████████╗ ██████╗ ██████╗ ███████╗", &
        "    ██║██╔════╝██╔═══██╗╚══██╔══╝██╔═══██╗██╔══██╗██╔════╝", &
        "    ██║███████╗██║   ██║   ██║   ██║   ██║██████╔╝█████╗", &
        "    ██║╚════██║██║   ██║   ██║   ██║   ██║██╔═══╝ ██╔══╝", &
        "    ██║███████║╚██████╔╝   ██║   ╚██████╔╝██║     ███████╗", &
        "    ╚═╝╚══════╝ ╚═════╝    ╚═╝    ╚═════╝ ╚═╝     ╚══════╝" &
    ]

    character(len=*), parameter, public :: transition_banner(*) = [ &
        character(len=compact_banner_row_bytes) :: &
        "    ████████╗██████╗  █████╗ ███╗   ██╗███████╗", &
        "    ╚══██╔══╝██╔══██╗██╔══██╗████╗  ██║██╔════╝", &
        "       ██║   ██████╔╝███████║██╔██╗ ██║███████╗", &
        "       ██║   ██╔══██╗██╔══██║██║╚██╗██║╚════██║", &
        "       ██║   ██║  ██║██║  ██║██║ ╚████║███████║", &
        "       ╚═╝   ╚═╝  ╚═╝╚═╝  ╚═╝╚═╝  ╚═══╝╚══════╝" &
    ]

    character(len=*), parameter, public :: biorthtransform_banner(*) = [ &
        character(len=3*80) :: &
        "    ██████╗    ██╗    ██████╗    ██████╗    ████████╗   ██╗  ██╗", &
        "    ██╔══██╗   ██║   ██╔═══██╗   ██╔══██╗   ╚══██╔══╝   ██║  ██║", &
        "    ██████╔╝   ██║   ██║   ██║   ██████╔╝      ██║      ███████║", &
        "    ██╔══██╗   ██║   ██║   ██║   ██╔══██╗      ██║      ██╔══██║", &
        "    ██████╔╝   ██║   ╚██████╔╝   ██║  ██║      ██║      ██║  ██║", &
        "    ╚═════╝    ╚═╝    ╚═════╝    ╚═╝  ╚═╝      ╚═╝      ╚═╝  ╚═╝" &
    ]


    character(len=*), parameter, public :: g_factor_banner(*) = [ &
        character(len=185) :: &
        "     ██████╗       ███████╗ █████╗  ██████╗████████╗ ██████╗ ██████╗", &
        "    ██╔════╝       ██╔════╝██╔══██╗██╔════╝╚══██╔══╝██╔═══██╗██╔══██╗", &
        "    ██║  ███╗█████╗█████╗  ███████║██║        ██║   ██║   ██║██████╔╝", &
        "    ██║   ██║╚════╝██╔══╝  ██╔══██║██║        ██║   ██║   ██║██╔══██╗", &
        "    ╚██████╔╝      ██║     ██║  ██║╚██████╗   ██║   ╚██████╔╝██║  ██║", &
        "     ╚═════╝       ╚═╝     ╚═╝  ╚═╝ ╚═════╝   ╚═╝    ╚═════╝ ╚═╝  ╚═╝" &
    ]

    character(len=*), parameter, public :: jj2lsj_banner(*) = [ &
        character(len=156) :: &
        "         ██╗     ██╗               ██╗      ██╗     ███████╗     ██╗", &
        "         ██║     ██║               ╚██╗     ██║     ██╔════╝     ██║", &
        "         ██║     ██║    █████╗█████╗╚██╗    ██║     ███████╗     ██║", &
        "    ██   ██║██   ██║    ╚════╝╚════╝██╔╝    ██║     ╚════██║██   ██║", &
        "    ╚█████╔╝╚█████╔╝               ██╔╝     ███████╗███████║╚█████╔╝", &
        "     ╚════╝  ╚════╝                ╚═╝      ╚══════╝╚══════╝ ╚════╝" &
    ]

contains

    function angular_startup_files(descriptor_path, header_path, lbl_directory) result(inputs)
        character(*), intent(in) :: descriptor_path, header_path, lbl_directory
        character(len=:), allocatable :: inputs(:)

        allocate(character(max(128, 18+len(descriptor_path), 18+len(header_path), 18+len(lbl_directory))) :: inputs(3))
        inputs(:) = [character(128) :: descriptor_input, header_input, ""]
        if (len(descriptor_path) > 0) inputs(1) = "CSF descriptor    "//descriptor_path
        if (len(header_path) > 0) inputs(2) = "CSF header        "//header_path
        if (len(lbl_directory) > 0) inputs(3) = "LBL prefix data   "//lbl_directory
    end function angular_startup_files

    function estimator_startup_files(header_path) result(inputs)
        character(*), intent(in) :: header_path
        character(len=:), allocatable :: inputs(:)

        allocate(character(max(128, 18+len(header_path))) :: inputs(size(wfn_estimator_startup%inputs)))
        inputs(:) = wfn_estimator_startup%inputs
        if (len(header_path) > 0) inputs(2) = "CSF header        "//header_path
    end function estimator_startup_files
end module program_banners
