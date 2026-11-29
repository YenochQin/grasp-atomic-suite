LSJ_READER_MODULES := load_initial_lsj_labels_interface.mod load_final_lsj_labels_interface.mod
APP_TRACKED_MODULES := $(LSJ_READER_MODULES) transition_lsj_probability.mod
APP_RETIRED_MODULES := $(APP_TRACKED_MODULES) write_lsj_transition_probability_interface.mod
ifeq ($(APP_NAME),rtransition_mpi)
APP_RETIRED_MODULES += sort_transition_angular_coefficients_interface.mod
endif
include ../../lib/legacy-application.mk

calculate_oscillator_strengths.o: write_transition_probability.o

# Check the paths and contents used by the last compile and link. GNU Make 3.81
# can miss a change when installation reuses a timestamp or finishes in the same second.
LSJ_MODULE_STATE := .calculate_oscillator_strengths.lsj-modules
LSJ_LINK_STATE := .calculate_oscillator_strengths.lsj-linked
lsj_quote = '$(subst ','"'"',$(1))'
lsj_checksums = $(if $(strip $(1)),$(shell cksum $(foreach path,$(1),$(call lsj_quote,$(path)))))
lsj_record = printf '%s\n' $(call lsj_quote,$(1)) > "$(2).tmp" && mv -f "$(2).tmp" "$(2)"

LSJ_MODULE_PROVIDERS := $(foreach module,$(APP_TRACKED_MODULES),\
    $(firstword $(wildcard $(addsuffix /$(module),$(GRASP_MODULE_DIRS)))))
TRANSITION_ARCHIVES := $(wildcard $(filter %/libtransition_common.a %/libtransition_serial.a,$(GRASP_ARCHIVES)))
LSJ_MODULE_INPUTS := $(strip $(GRASP_MODULE_ROOT) $(call lsj_checksums,$(LSJ_MODULE_PROVIDERS)))
LSJ_LINK_INPUTS := $(strip $(EXE) $(call lsj_checksums,$(TRANSITION_ARCHIVES)))
APP_EXTRA_CLEAN_FILES += $(LSJ_MODULE_STATE) $(LSJ_MODULE_STATE).tmp $(LSJ_MODULE_STATE).relink \
    $(LSJ_LINK_STATE) $(LSJ_LINK_STATE).tmp
APP_AFTER_LINK = $(call lsj_record,$(LSJ_LINK_INPUTS),$(LSJ_LINK_STATE))

ifneq ($(LSJ_MODULE_INPUTS),$(shell cat "$(LSJ_MODULE_STATE)" 2>/dev/null))
$(EXE) calculate_oscillator_strengths.o: lsj-rebuild
endif
ifneq ($(LSJ_LINK_INPUTS),$(shell cat "$(LSJ_LINK_STATE)" 2>/dev/null))
$(EXE): lsj-rebuild
endif
.PHONY: lsj-rebuild

calculate_oscillator_strengths.o: calculate_oscillator_strengths.f90
	rm -f "$(LSJ_MODULE_STATE)" "$(LSJ_LINK_STATE)"
	$(APP_COMPILE_FORTRAN) -o "$@" "calculate_oscillator_strengths.f90"
	$(call lsj_record,$(LSJ_MODULE_INPUTS),$(LSJ_MODULE_STATE))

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
