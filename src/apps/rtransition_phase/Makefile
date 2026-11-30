APP_NAME = rtransition_phase
EXE = $(GRASP)/bin/$(APP_NAME)
APP_LIBRARIES = transition_serial transition_common davidson_eigensolver spin_angular breit_angular_support core grasp_shared
APP_FC = $(FC)
APP_FFLAGS = $(FC_FLAGS)
APP_LDFLAGS = $(FC_LD)

OBJS = \
	write_transition_probability.o \
	calculate_oscillator_strengths.o \
	write_input_summary.o \
	rtransition_phase_main.o

include ../../lib/transition_common/legacy-transition.mk
