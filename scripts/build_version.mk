# Only main.cpp prints the revision. Recompile it when the label changes
# even if no C++ source changed, and leave an up-to-date build untouched.
# Keep a separate stamp for every CPU/CUDA object directory.
GIT_DESCRIBE := $(GIT_DESCRIBE)
mbs_main_object := $(filter src/main.o %/src/main.o,$(OBJECTS))
mbs_version_file := $(if $(filter src/main.o,$(mbs_main_object)),build/root_cpu/,$(dir $(mbs_main_object))).mbs-version
mbs_version_label := $(GIT_DESCRIBE)$(GPU_GRID_TAG)

$(mbs_main_object): $(mbs_version_file)
ifneq ($(shell cat "$(mbs_version_file)" 2>/dev/null),$(mbs_version_label))
.PHONY: mbs_revision_changed
$(mbs_version_file): mbs_revision_changed
endif
$(mbs_version_file):
	@mkdir -p "$(@D)"
	@printf '%s\n' '$(subst ','"'"',$(mbs_version_label))' > "$@.tmp.$$$$" && mv -f "$@.tmp.$$$$" "$@"
