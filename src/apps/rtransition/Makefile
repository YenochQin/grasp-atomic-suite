APP_NAME = rtransition
EXE = $(GRASP)/bin/transition
APP_LIBRARIES = transition_serial transition_common davidson_eigensolver spin_angular breit_angular_support core grasp_shared
APP_FC = $(FC)
APP_FFLAGS = $(FC_FLAGS)
APP_LDFLAGS = $(FC_LD)

OBJS = \
	rtransition_main.o

include ../../lib/transition_common/legacy-transition.mk
