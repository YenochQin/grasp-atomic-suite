EXE=rtransition
LIBRARIES="transition_serial transition_common davidson_eigensolver spin_angular breit_angular_support core grasp_shared"
LAPACK=true
ISMPI=false
FILES="
write_transition_probability.f90
calculate_oscillator_strengths.f90
rtransition_main.f90

# Implementation not compiled in the original makefile
#load_csf_basis_data.f90 load_csf_basis_data_interface.f90
"
LEGACY_MAKE_RULES=../../lib/transition_common/legacy-transition.mk
. ../../lib/generate_legacy_makefile.sh || return
generate-cmakelists > "$CMAKELISTSTXT"
