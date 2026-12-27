# Use in combination with the stock GPU makefile. Never overwrite the FullAuto executable.
PO_DIR := ../experiments/po_tmatrix
PO_CU := $(OBJDIR)/po_tmatrix.o
PO_PAIR := $(OBJDIR)/po_pair_host.o
PO_POLAR := $(OBJDIR)/po_polar.so
PO_LINK := $(filter-out $(OBJDIR)/src/main.o $(OBJDIR)/src/cuda/GpuDiffraction.o,$(OBJECTS))
.PHONY: po_cuda
po_cuda: $(PO_CU) $(PO_PAIR) $(PO_LINK) | $(PO_POLAR)
	$(CXX) $(CXXFLAGS) $^ -o $(PO_DIR)/po_cuda $(LDFLAGS)
	cp $(PO_POLAR) $(PO_DIR)/po_polar.so
$(PO_PAIR): $(PO_DIR)/po_pair_host.cpp $(PO_DIR)/po_field.h $(PO_DIR)/path_pairs.h $(PO_DIR)/gpu.mk
	@mkdir -p $(dir $@)
	$(CXX) $(CXXFLAGS) $(INCLUDES) -c $< -o $@
$(PO_POLAR): $(PO_DIR)/po_polar.cu $(PO_DIR)/gpu.mk | cuda_check
	@mkdir -p $(dir $@)
	$(NVCC) $(NVCCFLAGS) --fmad=false --shared --cudart shared -Xcompiler -fPIC $< -o $@
$(PO_CU): $(PO_DIR)/po_cuda.cu $(PO_DIR)/go_ray.cuh $(PO_DIR)/gpu.mk | cuda_check
	@mkdir -p $(dir $@)
	$(NVCC) $(NVCCFLAGS) $(DEPFLAGS) -MF $(@:.o=.d) -MT $@ -DUSE_CUDA -I$(CUDA_PATH)/include $(INCLUDES) -c $< -o $@
-include $(PO_CU:.o=.d) $(PO_PAIR:.o=.d)
