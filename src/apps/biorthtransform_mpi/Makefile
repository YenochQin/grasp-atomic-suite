APP_NAME = biorthtransform_mpi
EXE = $(GRASP)/bin/$(APP_NAME)
APP_LIBRARIES = biorthogonal_common spin_angular breit_angular_support grasp_mpi core grasp_shared
APP_FC = $(FC_MPI)
APP_FFLAGS = $(FC_MPIFLAGS)
APP_LDFLAGS = $(FC_MPILD)

OBJS = \
	open_biorthogonal_angular_cache.o \
	calculate_orbital_overlap_matrix.o \
	select_biorthogonal_symmetries.o \
	read_state_mixing_coefficients.o \
	calculate_subshell_overlap.o \
	prepare_biorthogonal_subshells.o \
	read_biorthogonal_mcp.o \
	write_biorthogonal_mcp.o \
	configure_radial_grid.o \
	load_biorthogonal_csf_basis_mpi.o \
	load_merged_csf_basis.o \
	apply_subshell_transfer.o \
	apply_occupation_factor.o \
	transform_ci_coefficients.o \
	transform_orbital_sets.o \
	biorthtransform_mpi_main.o

include ../../lib/biorthogonal_common/legacy-biorthogonal.mk
