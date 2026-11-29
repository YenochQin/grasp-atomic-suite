APP_RETIRED_MODULES = load_initial_lsj_labels_interface.mod load_final_lsj_labels_interface.mod \
	write_lsj_transition_probability_interface.mod
ifeq ($(APP_NAME),rtransition_mpi)
APP_RETIRED_MODULES += sort_transition_angular_coefficients_interface.mod
endif
include ../../lib/legacy-application.mk

calculate_oscillator_strengths.o: write_transition_probability.o

ifneq ($(filter transition_serial,$(APP_LIBRARIES)),)
# Record the LSJ interfaces selected in compiler search order. A same-second
# install can remove one of these paths without Make seeing a newer timestamp.
LSJ_MODULE_STATE := .calculate_oscillator_strengths.lsj-modules
LSJ_RELINK_PENDING := $(LSJ_MODULE_STATE).relink
LSJ_MODULE_PROVIDERS := $(strip $(GRASP_MODULE_ROOT) $(foreach module,$(APP_RETIRED_MODULES),\
    $(firstword $(wildcard $(addsuffix /$(module),$(GRASP_MODULE_DIRS))))))
APP_EXTRA_CLEAN_FILES += $(LSJ_MODULE_STATE) $(LSJ_MODULE_STATE).tmp $(LSJ_RELINK_PENDING)
APP_AFTER_LINK = rm -f "$(LSJ_RELINK_PENDING)"

ifneq ($(LSJ_MODULE_PROVIDERS),$(shell cat "$(LSJ_MODULE_STATE)" 2>/dev/null))
$(EXE) calculate_oscillator_strengths.o: lsj-rebuild
endif
ifneq ($(wildcard $(LSJ_RELINK_PENDING)),)
$(EXE): lsj-rebuild
endif
.PHONY: lsj-rebuild

calculate_oscillator_strengths.o: calculate_oscillator_strengths.f90
	touch "$(LSJ_RELINK_PENDING)"
	rm -f "$(LSJ_MODULE_STATE)"
	$(APP_COMPILE_FORTRAN) -o "$@" "calculate_oscillator_strengths.f90"
	printf '%s\n' '$(subst ','"'"',$(LSJ_MODULE_PROVIDERS))' > "$(LSJ_MODULE_STATE).tmp"
	mv -f "$(LSJ_MODULE_STATE).tmp" "$(LSJ_MODULE_STATE)"
endif

ifeq ($(APP_NAME),rtransition_phase)
calculate_oscillator_strengths.o: write_input_summary.o
else ifeq ($(APP_NAME),rtransition_mpi)
read_transition_options.o: calculate_biorthogonal_overlap.o read_multipole_options.o
write_transition_angular_coefficients.o: open_transition_angular_cache.o
merge_transition_csf_bases.o: load_final_transition_basis.o load_initial_transition_basis.o merge_transition_basis_records.o
calculate_oscillator_strengths.o: read_transition_angular_coefficients.o \
	write_transition_angular_coefficients.o write_transition_csf_weights.o
endif
$(APP_NAME)_main.o: $(filter-out $(APP_NAME)_main.o,$(OBJS))
