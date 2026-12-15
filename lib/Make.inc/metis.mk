# Detect optional METIS support in MPI builds.
METIS ?= auto
METIS_CONFIG_FILE := .metis-build-config

ifeq ($(MODE),$(MODE_PARALL))
ifneq ($(MAKECMDGOALS),clean)
ifeq ($(METIS),no)
METIS_BUILD_SUMMARY := METIS support disabled (METIS=no).
else
ifeq ($(filter auto yes,$(METIS)),)
$(error METIS must be auto, yes, or no)
endif

METIS_DIR ?= $(or $(METIS_HOME),\
                  $(if $(PETSC_DIR),$(PETSC_DIR)$(addprefix /,$(PETSC_ARCH))),\
                  $(if $(filter yes,$(PETSC)),$(shell $(PKG_CONFIG) --variable=prefix PETSc 2>/dev/null)))
METIS_LIBDIR ?= $(if $(wildcard $(METIS_DIR)/lib64/libmetis.*),$(METIS_DIR)/lib64,$(METIS_DIR)/lib)
METIS_CPPFLAGS ?= $(if $(METIS_DIR),-I$(METIS_DIR)/include)
METIS_LIBS ?= $(if $(METIS_DIR),-L$(METIS_LIBDIR) -Xlinker -rpath -Xlinker $(METIS_LIBDIR)) -lmetis -lm

# Compile and link both entry points without running the probe, then read the header's index width.
METIS_INDEX_BITS := $(shell \
	printf '%s\n' '\#include <metis.h>' \
	  'int main(void) {' \
	  '  idx_t options[METIS_NOPTIONS];' \
	  '  return METIS_SetDefaultOptions(options) + METIS_PartGraphKway(0,0,0,0,0,0,0,0,0,0,options,0,0);' \
	  '}' | $(CC) $(CPPFLAGS) $(METIS_CPPFLAGS) $(CFLAGS) $(LDFLAGS) -x c - -x none $(METIS_LIBS) -o /dev/null 2>/dev/null && \
	printf '%s\n' IDXTYPEWIDTH | $(CC) $(CPPFLAGS) $(METIS_CPPFLAGS) -include metis.h -E -P -x c - 2>/dev/null | tail -n 1)
ifneq ($(filter 32 64,$(METIS_INDEX_BITS)),)
METIS_DEFINES := -DWITH_METIS -DMHDG_METIS_INDEX_BITS=$(METIS_INDEX_BITS)
LIB += $(METIS_LIBS)
METIS_BUILD_SUMMARY := METIS support enabled ($(METIS_INDEX_BITS)-bit indices).
else
METIS_UNAVAILABLE := Could not compile and link METIS with a 32- or 64-bit index header. Set METIS_DIR to a usable installation.
ifeq ($(METIS),yes)
$(error $(METIS_UNAVAILABLE))
endif
$(warning WARNING: $(METIS_UNAVAILABLE) Building without METIS. MPI will use geometric partitioning.)
METIS_BUILD_SUMMARY := WARNING: Built without METIS. MPI will use geometric partitioning.
endif
endif
endif
endif

# Relink when the selected library changes, including in an incremental build.
.PHONY: force-metis-build-config
force-metis-build-config:

$(METIS_CONFIG_FILE) : force-metis-build-config
	@printf '%s\n' '$(METIS_DEFINES)' '$(if $(METIS_DEFINES),$(METIS_LIBS))' > $@.tmp
	@$(CMP) -s $@.tmp $@ || mv $@.tmp $@
	@$(RM) $@.tmp
