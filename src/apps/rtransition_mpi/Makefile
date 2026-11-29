APP_NAME = rtransition_mpi
EXE = $(GRASP)/bin/$(APP_NAME)
APP_LIBRARIES = transition_common davidson_eigensolver spin_angular breit_angular_support grasp_mpi core grasp_shared
APP_FC = $(FC_MPI)
APP_FFLAGS = $(FC_MPIFLAGS)
APP_LDFLAGS = $(FC_MPILD)

OBJS = \
	open_transition_angular_cache.o \
	calculate_biorthogonal_overlap.o \
	write_transition_csf_weights.o \
	write_transition_level_energies.o \
	read_multipole_options.o \
	read_transition_options.o \
	load_initial_transition_basis.o \
	load_final_transition_basis.o \
	read_transition_angular_coefficients.o \
	write_transition_angular_coefficients.o \
	merge_transition_basis_records.o \
	merge_transition_csf_bases.o \
	write_transition_probability.o \
	calculate_oscillator_strengths.o \
	rtransition_mpi_main.o

include ../../lib/transition_common/legacy-transition.mk
