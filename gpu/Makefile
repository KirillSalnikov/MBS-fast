ROOT := ..
SRC_DIR := $(ROOT)/src
CUDA_PATH ?= /usr/local/cuda
CUDA_LIB_PATH ?= $(if $(wildcard $(CUDA_PATH)/lib64/libcudart.so),$(CUDA_PATH)/lib64,$(CUDA_PATH)/targets/x86_64-linux/lib)

CXX_ORIGIN := $(origin CXX)
CXX ?= g++
NVCC ?= $(if $(wildcard $(CUDA_PATH)/bin/nvcc),$(CUDA_PATH)/bin/nvcc,nvcc)
CUDA_HOST_CXX ?= $(shell bash $(ROOT)/scripts/select_cuda_host_compiler.sh "$(NVCC)" "$(CXX)")
CUDA_HOST_COMPAT := $(abspath $(SRC_DIR)/cuda/CudaHostCompat.h)
ifeq ($(CXX_ORIGIN),default)
CXX := $(CUDA_HOST_CXX)
endif
USE_MPI ?= 0
GPU_PRECISION ?= double
GPU_FAST_MATH ?= 0
GPU_PHASE_TRIG ?= precise
GPU_PHASE_EDGES ?= polygon
GPU_LTO ?= 1

ifeq ($(filter float fp32 double fp64,$(GPU_PRECISION)),)
$(error GPU_PRECISION must be one of: fp32, float, fp64, double)
endif
ifneq ($(filter 0 1,$(GPU_FAST_MATH)),$(GPU_FAST_MATH))
$(error GPU_FAST_MATH must be 0 or 1)
endif
ifeq ($(filter precise consumer reduced double_single,$(GPU_PHASE_TRIG)),)
$(error GPU_PHASE_TRIG must be one of: precise, consumer, reduced, double_single)
endif
ifneq ($(filter 0 1,$(GPU_LTO)),$(GPU_LTO))
$(error GPU_LTO must be 0 or 1)
endif
ifneq ($(filter 0 1,$(USE_MPI)),$(USE_MPI))
$(error USE_MPI must be 0 or 1)
endif

ifneq ($(filter float fp32,$(GPU_PRECISION)),)
GPU_PRECISION_CANON := float
GPU_PRECISION_LABEL := fp32
GPU_PRECISION_DEFINES := -DMBS_GPU_FP32 -DMBS_GPU_FLOAT
else
GPU_PRECISION_CANON := double
GPU_PRECISION_LABEL := fp64
GPU_PRECISION_DEFINES := -DMBS_GPU_FP64
endif
ifeq ($(GPU_PHASE_TRIG),consumer)
ifneq ($(GPU_PRECISION_CANON),float)
$(error GPU_PHASE_TRIG=consumer requires GPU_PRECISION=fp32 or float)
endif
GPU_PHASE_DEFINES := -DMBS_GPU_PHASE_FP32
GPU_PHASE_SUFFIX := _consumer
else ifeq ($(GPU_PHASE_TRIG),reduced)
ifneq ($(GPU_PRECISION_CANON),float)
$(error GPU_PHASE_TRIG=reduced requires GPU_PRECISION=fp32 or float)
endif
GPU_PHASE_DEFINES := -DMBS_GPU_PHASE_REDUCED
GPU_PHASE_SUFFIX := _reduced
else ifeq ($(GPU_PHASE_TRIG),double_single)
ifneq ($(GPU_PRECISION_CANON),float)
$(error GPU_PHASE_TRIG=double_single requires GPU_PRECISION=fp32 or float)
endif
ifneq ($(GPU_FAST_MATH),0)
$(error GPU_PHASE_TRIG=double_single requires GPU_FAST_MATH=0)
endif
GPU_PHASE_DEFINES := -DMBS_GPU_PHASE_DS
GPU_PHASE_SUFFIX := _ds
else
GPU_PHASE_DEFINES :=
GPU_PHASE_SUFFIX :=
endif

ifeq ($(filter polygon local,$(GPU_PHASE_EDGES)),)
$(error GPU_PHASE_EDGES must be polygon or local)
endif
ifeq ($(GPU_PHASE_EDGES),local)
ifneq ($(GPU_PHASE_TRIG),double_single)
$(error GPU_PHASE_EDGES=local is experimental and requires GPU_PHASE_TRIG=double_single)
endif
GPU_PHASE_DEFINES += -DMBS_GPU_LOCAL_PHASE_EDGES
GPU_PHASE_SUFFIX := $(GPU_PHASE_SUFFIX)_local_edges
endif

# Double-single vertex-phase arithmetic: fused (default) or legacy (the
# general two-word operators used before; kept for A/B comparisons).
GPU_DS_PHASE ?= fused
GPU_DS_APERTURE ?= reference
ifeq ($(GPU_DS_APERTURE),contour)
ifneq ($(GPU_PHASE_TRIG)/$(GPU_DS_PHASE)/$(GPU_PHASE_EDGES),double_single/fused/polygon)
$(error GPU_DS_APERTURE=contour requires double_single, fused phases and polygon edges)
endif
GPU_PHASE_DEFINES += -DMBS_GPU_PO_CONTOUR
GPU_PHASE_SUFFIX := $(GPU_PHASE_SUFFIX)_contour
else ifneq ($(GPU_DS_APERTURE),reference)
$(error GPU_DS_APERTURE must be reference or contour)
endif
ifeq ($(filter fused legacy,$(GPU_DS_PHASE)),)
$(error GPU_DS_PHASE must be fused or legacy)
endif
ifeq ($(GPU_DS_PHASE)/$(GPU_PHASE_TRIG),legacy/double_single)
GPU_PHASE_DEFINES += -DMBS_GPU_DS_LEGACY_PHASE
GPU_PHASE_SUFFIX := $(GPU_PHASE_SUFFIX)_legacy_phase
endif

# Checkpoint compatibility for legacy double-single binaries which rounded
# grid coordinates to float before evaluating the trigonometric functions.
GPU_GRID_ANGLES ?= precise
GPU_GRID_TAG :=
ifneq ($(GPU_GRID_ANGLES),precise)
ifneq ($(GPU_GRID_ANGLES)/$(GPU_PHASE_TRIG)/$(GPU_DS_PHASE)/$(GPU_PHASE_EDGES),legacy_fp32/double_single/legacy/polygon)
$(error GPU_GRID_ANGLES must be precise, or legacy_fp32 with GPU_PHASE_TRIG=double_single GPU_DS_PHASE=legacy GPU_PHASE_EDGES=polygon)
endif
GPU_PHASE_DEFINES += -DMBS_GPU_LEGACY_GRID_ANGLES
GPU_PHASE_SUFFIX := $(GPU_PHASE_SUFFIX)_legacy_grid
GPU_GRID_TAG := -grid-fp32
endif

FAST_SUFFIX := $(if $(filter 1,$(GPU_FAST_MATH)),_fast,)
MPI_SUFFIX := $(if $(filter 1,$(USE_MPI)),_mpi,)
LTO_SUFFIX := $(if $(filter 1,$(GPU_LTO)),_lto,)
TARGET ?= bin/mbs_po_gpu$(MPI_SUFFIX)_$(GPU_PRECISION_CANON)$(GPU_PHASE_SUFFIX)$(FAST_SUFFIX)
GPU_ARCH ?= $(shell nvidia-smi --query-gpu=compute_cap --format=csv,noheader 2>/dev/null | head -1 | tr -d '.' | sed 's/[^0-9].*//')
GPU_ARCH := $(if $(GPU_ARCH),$(GPU_ARCH),86)
OBJDIR ?= build/$(GPU_PRECISION_LABEL)$(GPU_PHASE_SUFFIX)$(FAST_SUFFIX)$(MPI_SUFFIX)$(LTO_SUFFIX)_sm$(GPU_ARCH)/obj

ifeq ($(USE_MPI),1)
CXX := mpicxx
endif

CPU_MODEL := $(shell lscpu 2>/dev/null | sed -n 's/^Model name:[[:space:]]*//p' | head -1)
ARCH_FLAGS ?= $(shell bash $(ROOT)/scripts/detect_arch_flags.sh "$(CXX)")
GIT_DESCRIBE ?= $(shell git -C $(ROOT) describe --tags --always --dirty --long 2>/dev/null || echo unknown)
OPT_FLAGS ?= -O3 -funroll-loops
CXXFLAGS ?= $(OPT_FLAGS) $(ARCH_FLAGS) -std=gnu++11 -fopenmp
CXXFLAGS += -DUSE_CUDA -DMBS_GPU_DEFAULT_ON -DMBS_GPU_BUILD_ARCH=$(GPU_ARCH) \
            -DMBS_GIT_DESCRIBE=\"$(GIT_DESCRIBE)$(GPU_GRID_TAG)\" -I$(CUDA_PATH)/include
EXTRA_CXXFLAGS ?=
CXXFLAGS += $(EXTRA_CXXFLAGS)
ifeq ($(USE_MPI),1)
CXXFLAGS += -DUSE_MPI
endif
# This target links the native PO tracer and controller from the same tree.
NATIVE_PREFIX_OUTPUT ?= 1
CXXFLAGS += -DMBS_NATIVE_ORIENTATION_PREFIX_OUTPUT=$(NATIVE_PREFIX_OUTPUT)
LDFLAGS ?= -lm -lgomp -L$(CUDA_LIB_PATH) -lcufft -lcudart
# FullAuto loads SQLite and zstd at runtime. Older glibc sysroots keep
# dlopen, dlsym and dlclose in a separate library.
LDFLAGS += -ldl
GPU_LTO_FLAGS ?= -flto=auto
ifeq ($(GPU_LTO),1)
override CXXFLAGS += $(GPU_LTO_FLAGS)
override LDFLAGS += $(GPU_LTO_FLAGS)
endif
DEPFLAGS := -MMD -MP

NVCCFLAGS ?= -O3 -std=c++11 -arch=sm_$(GPU_ARCH) -U_GNU_SOURCE -D_DEFAULT_SOURCE -D_XOPEN_SOURCE=700
override NVCCFLAGS += -ccbin $(CUDA_HOST_CXX) -include $(CUDA_HOST_COMPAT)
override NVCCFLAGS += -Xcompiler -fopenmp
override NVCCFLAGS += $(GPU_PRECISION_DEFINES)
override CXXFLAGS += $(GPU_PRECISION_DEFINES)
override NVCCFLAGS += $(GPU_PHASE_DEFINES)
override CXXFLAGS += $(GPU_PHASE_DEFINES)
ifeq ($(GPU_FAST_MATH),1)
override NVCCFLAGS += --use_fast_math
override CXXFLAGS += -DMBS_GPU_FAST_MATH
endif

INCLUDES := -I$(SRC_DIR) -I$(SRC_DIR)/math -I$(SRC_DIR)/handler \
            -I$(SRC_DIR)/common -I$(SRC_DIR)/geometry \
            -I$(SRC_DIR)/geometry/intrinsic -I$(SRC_DIR)/geometry/sse \
            -I$(SRC_DIR)/particle -I$(SRC_DIR)/scattering \
            -I$(SRC_DIR)/tracer -I$(SRC_DIR)/splitting \
            -I$(SRC_DIR)/cuda -I$(SRC_DIR)/bigint

SOURCES := $(shell find $(SRC_DIR) -name '*.cpp') \
           $(shell find $(SRC_DIR)/bigint -name '*.cc' 2>/dev/null) \
           $(shell find $(SRC_DIR) -name '*.cu')
OBJECTS := $(patsubst $(ROOT)/%,$(OBJDIR)/%.o,$(SOURCES))
OBJECTS := $(OBJECTS:.cpp.o=.o)
OBJECTS := $(OBJECTS:.cc.o=.o)
OBJECTS := $(OBJECTS:.cu.o=.o)
DEPS := $(OBJECTS:.o=.d)

all: $(TARGET)

include $(ROOT)/scripts/build_version.mk

# Only the isolated, host-side FEM pilot needs C++17.
$(filter %/PrismPairControl.o,$(OBJECTS)): override CXXFLAGS += -std=gnu++17
# Preserve double-precision geometry at the grazing auxiliary paths.
$(OBJDIR)/src/cuda/PrismPairs.o: override NVCCFLAGS := $(filter-out -std=% --use_fast_math,$(NVCCFLAGS)) -std=c++17 --fmad=false --prec-div=true --prec-sqrt=true

# Preserve the scalar primitive's operation order in the FP64 analytic mean,
# independently of the diffraction kernel's precision/trigonometry profile.
$(OBJDIR)/src/cuda/GpuAnalyticMean.o: NVCCFLAGS += --fmad=false

cuda_check:
	@$(NVCC) --version >/dev/null 2>&1 || { \
		echo "CUDA compiler not found: $(NVCC)" >&2; \
		echo "Set CUDA_PATH=/path/to/cuda or NVCC=/path/to/nvcc." >&2; \
		exit 1; \
	}
	@$(CUDA_HOST_CXX) --version >/dev/null 2>&1 || { \
		echo "CUDA-compatible host compiler not found: $(CUDA_HOST_CXX)" >&2; \
		echo "Install a GCC version supported by this CUDA toolkit or set CUDA_HOST_CXX." >&2; \
		exit 1; \
	}

$(OBJECTS): | cuda_check
$(TARGET): | cuda_check

$(TARGET): $(OBJECTS)
	@mkdir -p $(dir $@)
	@echo "CUDA GPU build"
	@echo "CPU: $(CPU_MODEL)"
	@echo "CXX: $(CXX)"
	@echo "CUDA_HOST_CXX: $(CUDA_HOST_CXX)"
	@echo "GPU_PRECISION: $(GPU_PRECISION_LABEL) ($(GPU_PRECISION_CANON) storage)"
	@echo "GPU_PHASE_TRIG: $(GPU_PHASE_TRIG)"
	@echo "GPU_PHASE_EDGES: $(GPU_PHASE_EDGES)"
	@echo "GPU_GRID_ANGLES: $(GPU_GRID_ANGLES)"
	@echo "GPU_FAST_MATH: $(GPU_FAST_MATH)"
	@echo "GPU_LTO: $(GPU_LTO)"
	@echo "USE_MPI: $(USE_MPI)"
	@echo "GPU_ARCH: sm_$(GPU_ARCH)"
	@echo "CXXFLAGS: $(CXXFLAGS)"
	@echo "NVCCFLAGS: $(NVCCFLAGS)"
	$(CXX) $(CXXFLAGS) -o $@ $^ $(LDFLAGS)

$(OBJDIR)/%.o: $(ROOT)/%.cpp
	@mkdir -p $(dir $@)
	$(CXX) $(CXXFLAGS) $(DEPFLAGS) $(INCLUDES) -c $< -o $@

$(OBJDIR)/%.o: $(ROOT)/%.cc
	@mkdir -p $(dir $@)
	$(CXX) $(CXXFLAGS) $(DEPFLAGS) $(INCLUDES) -c $< -o $@

$(OBJDIR)/%.o: $(ROOT)/%.cu
	@mkdir -p $(dir $@)
	$(NVCC) $(NVCCFLAGS) $(DEPFLAGS) -MF $(@:.o=.d) -MT $@ -DUSE_CUDA -I$(CUDA_PATH)/include $(INCLUDES) -c $< -o $@

# Convex clipping must retain the CPU predicate operation order. Do not
# inherit approximate division/trigonometry from an optional fast PO build.
$(OBJDIR)/src/cuda/GpuConvexQueue.o: $(ROOT)/src/cuda/GpuConvexQueueMath.cuh $(ROOT)/src/cuda/GpuConvexQueue.h $(ROOT)/src/cuda/GpuFacetWavefront.cuh $(ROOT)/src/cuda/GpuSplitWavefront.cuh $(ROOT)/src/cuda/GpuTraceWorkspace.cuh $(ROOT)/src/cuda/GpuTraceReuse.cuh
$(OBJDIR)/src/cuda/GpuConvexQueue.o: NVCCFLAGS += --fmad=false --prec-div=true --prec-sqrt=true
$(OBJDIR)/src/cuda/GpuDiffraction.o: $(ROOT)/src/cuda/GpuPhaseReduction.cuh $(ROOT)/src/cuda/DoubleSingle.cuh

float:
	$(MAKE) GPU_PRECISION=float GPU_PHASE_TRIG=precise GPU_FAST_MATH=0 TARGET=bin/mbs_po_gpu_float all

float_consumer:
	$(MAKE) GPU_PRECISION=float GPU_PHASE_TRIG=consumer GPU_FAST_MATH=0 TARGET=bin/mbs_po_gpu_float_consumer all

float_ds:
	$(MAKE) GPU_PRECISION=float GPU_PHASE_TRIG=double_single GPU_FAST_MATH=0 TARGET=bin/mbs_po_gpu_float_ds all

fp32_ds: float_ds

.PHONY: fp32_ds_contour
fp32_ds_contour:
	$(MAKE) GPU_PRECISION=float GPU_PHASE_TRIG=double_single GPU_DS_APERTURE=contour GPU_FAST_MATH=0 all

# The double-single profile with the previous vertex-phase arithmetic, under
# its own binary name, for A/B comparisons with the fused default.
float_ds_legacy:
	$(MAKE) GPU_PRECISION=float GPU_PHASE_TRIG=double_single GPU_DS_PHASE=legacy GPU_GRID_ANGLES=precise GPU_FAST_MATH=0 TARGET=bin/mbs_po_gpu_float_ds_legacy all

# Only for validated checkpoints made with the original FP32 angle tables.
float_ds_legacy_grid:
	$(MAKE) GPU_PRECISION=float GPU_PHASE_TRIG=double_single GPU_DS_PHASE=legacy GPU_PHASE_EDGES=polygon GPU_GRID_ANGLES=legacy_fp32 GPU_FAST_MATH=0 TARGET=bin/mbs_po_gpu_float_ds_legacy_grid all

float_reduced:
	$(MAKE) GPU_PRECISION=float GPU_PHASE_TRIG=reduced GPU_FAST_MATH=0 TARGET=bin/mbs_po_gpu_float_reduced all

double:
	$(MAKE) GPU_PRECISION=double GPU_FAST_MATH=0 TARGET=bin/mbs_po_gpu_double all

float_fast:
	$(MAKE) GPU_PRECISION=float GPU_PHASE_TRIG=precise GPU_FAST_MATH=1 TARGET=bin/mbs_po_gpu_float_fast all

double_fast:
	$(MAKE) GPU_PRECISION=double GPU_FAST_MATH=1 TARGET=bin/mbs_po_gpu_double_fast all

fp32: float

fp32_consumer: float_consumer

fp32_reduced: float_reduced

fp64: double

fp32_fast: float_fast

fp64_fast: double_fast

precision_matrix: float_ds float float_consumer float_reduced double float_fast double_fast

double_fast_mpi:
	$(MAKE) USE_MPI=1 GPU_PRECISION=double GPU_FAST_MATH=1 TARGET=bin/mbs_po_gpu_mpi_double_fast all

float_debug:
	$(MAKE) GPU_PRECISION=float GPU_FAST_MATH=1 \
		TARGET=bin/mbs_po_gpu_float_debug \
		OBJDIR=build/float_debug/obj \
		EXTRA_CXXFLAGS=-DMBS_DEBUG_HELP all

double_debug:
	$(MAKE) GPU_PRECISION=double GPU_FAST_MATH=1 \
		TARGET=bin/mbs_po_gpu_double_debug \
		OBJDIR=build/double_debug/obj \
		EXTRA_CXXFLAGS=-DMBS_DEBUG_HELP all

clean:
	rm -rf build bin

.PHONY: float_ds fp32_ds float_ds_legacy float_ds_legacy_grid all cuda_check float float_consumer float_reduced double float_fast double_fast fp32 fp32_consumer fp32_reduced fp64 fp32_fast fp64_fast \
	precision_matrix double_fast_mpi float_debug double_debug clean

-include $(DEPS)

# Frozen-allocation queue probe: no adaptive accuracy decisions in the harness.
bin/fullauto_queue_probe: ../tests/fullauto_queue_probe.cpp ../src/FullAuto.cpp ../src/FullAutoAdaptive.inc ../src/FullAutoTuning.inc $(filter-out %/main.o %/FullAuto.o,$(OBJECTS))
	@mkdir -p bin
	$(CXX) $(CXXFLAGS) $(INCLUDES) ../tests/fullauto_queue_probe.cpp $(filter-out %/main.o %/FullAuto.o,$(OBJECTS)) -o $@ $(LDFLAGS)

$(OBJDIR)/src/cuda/GpuDiffraction.o: $(ROOT)/src/cuda/GpuResidentPrepare.cuh $(ROOT)/src/cuda/GpuConvexQueueMath.cuh $(ROOT)/src/cuda/GpuConvexQueue.h

# Test a sequence of short-lived CPU producers using the real CUDA trace path.
TRACE_LIFETIME_WRAPS := cudaMalloc cudaMallocHost cudaFree cudaFreeHost \
	cudaStreamCreateWithFlags cudaStreamDestroy cudaEventCreate cudaEventDestroy
bin/gpu_trace_lifetime_probe: ../tests/gpu_trace_lifetime_probe.cpp $(filter-out %/main.o %/FullAuto.o,$(OBJECTS))
	@mkdir -p bin
	$(CXX) $(CXXFLAGS) $(INCLUDES) $^ -o $@ $(foreach call,$(TRACE_LIFETIME_WRAPS),-Wl,--wrap=$(call)) $(LDFLAGS)
