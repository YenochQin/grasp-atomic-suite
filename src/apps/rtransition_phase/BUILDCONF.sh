EXE=transition_phase
LIBRARIES="transition_serial transition_common davidson_eigensolver spin_angular breit_angular_support core grasp_shared"
LAPACK=true
ISMPI=false
FILES="
rtransition_phase_main.f90

# Implementation not compiled in the original makefile
#load_csf_basis_data.f90 load_csf_basis_data_interface.f90
"
LEGACY_MAKE_RULES=../../lib/transition_common/legacy-transition.mk
. ../../lib/generate_legacy_makefile.sh || return
generate-cmakelists > "$CMAKELISTSTXT"
