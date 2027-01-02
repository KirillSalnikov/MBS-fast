# Optional accelerator for coherent convex particles. The standard solver has no FEM dependency.
CXX ?= g++
HOST ?= $(CXX)
NVCC ?= nvcc
ARCH ?= 86
FEM_DIR ?= ../../FEM
REV ?= $(shell git rev-parse --verify HEAD 2>/dev/null || echo "local")
CFLAGS_HOST ?= -O3 -fopenmp -std=c++17 -Wall -Wextra
GPUFLAGS ?= -O3 -lineinfo -std=c++17
TAG = -DMBS_REV='"$(REV)"'
OBJS = build/main-$(REV).o
.PHONY: cuda cpu verify test test-gpu
cuda: bin/mbs_prism_fem_sm$(ARCH)
cpu: bin/mbs_prism_fem_cpu
verify:
	mkdir -p build bin
	python3 prepare.py "$(FEM_DIR)" build/fem
build/main-$(REV).o: Controller.cpp Publish.h Control.h AzimuthOrbit.h AngularControl.h AngularPlan.h AngularSurvey.h RankArc.h Diagnostics.h Transport.h | verify
	$(HOST) $(CFLAGS_HOST) $(TAG) -c $< -o $@
TRANSPORT_INPUTS = Transport.cu Transport.h BatchPlan.h PatchTransfer.h IceGeometry.h fem-source.sha256 prepare.py overlay.py paired.py compact.py diffraction.py guided.py GuideIndex.cuh FacetBin.h Loss.h BasalIncidence.h PlateCone.h ReflectionWindow.h FrontCapacity.h \
                   projected.py ProjectedWarp.cuh ApertureGuide.h PanelCursor.h FacetPower.h FacetSpectra.h \
                   rankarc.py RankArc.cuh RankArc.h phasehost.py PhaseHost.h PhaseArc.h PhaseDevice.cuh PhaseGrid.h AzimuthOrbit.h
build/cpu.o build/wide_cpu.o: $(TRANSPORT_INPUTS) | verify
	$(HOST) $(CFLAGS_HOST) $(if $(findstring wide,$@),-DMBS_WIDE_PATCH) -Ibuild/fem/src -x c++ -c $< -o $@
build/transport%.o: $(TRANSPORT_INPUTS) | verify
	$(NVCC) -x cu -Ibuild/fem/src $(GPUFLAGS) -arch=sm_$* -ccbin $(HOST) -Xcompiler -fopenmp -c $< -o $@
build/wide%.o: $(TRANSPORT_INPUTS) | verify
	$(NVCC) -DMBS_WIDE_PATCH -x cu -Ibuild/fem/src $(GPUFLAGS) -arch=sm_$* -ccbin $(HOST) -Xcompiler -fopenmp -c $< -o $@
bin/mbs_prism_fem_cpu: $(OBJS) build/cpu.o build/wide_cpu.o
	$(HOST) -fopenmp $^ -o $@
bin/mbs_prism_fem_sm$(ARCH): $(OBJS) build/transport$(ARCH).o build/wide$(ARCH).o
	$(NVCC) -std=c++17 -ccbin $(HOST) -Xcompiler -fopenmp $^ -o $@ -lcufft -lcublas
build/test_depth: TestDepth.cpp Control.h AngularControl.h AngularPlan.h Diagnostics.h Transport.h BatchPlan.h | verify
	$(HOST) $(CFLAGS_HOST) $< -o $@
build/test_angular: TestAngular.cpp Control.h AngularControl.h AngularPlan.h AngularSurvey.h RankArc.h Diagnostics.h Transport.h | verify
	$(HOST) $(CFLAGS_HOST) $< -o $@
build/test_rank_arc: TestRankArc.cpp RankArc.h | verify
	$(HOST) $(CFLAGS_HOST) $< -o $@
build/test_phase_arc: TestPhaseArc.cpp PhaseArc.h PhaseGrid.h | verify
	$(HOST) $(CFLAGS_HOST) $< -o $@
build/test_phase_host: TestPhaseHost.cpp Transport.h build/cpu.o build/wide_cpu.o
	$(HOST) $(CFLAGS_HOST) $< build/cpu.o build/wide_cpu.o -o $@
.PHONY: test-phase
test-phase: build/test_phase_arc build/test_phase_host
	./build/test_phase_arc
	OMP_NUM_THREADS=2 ./build/test_phase_host
build/coupling.o: TestCoupling.cpp Transport.h | verify
	$(HOST) $(CFLAGS_HOST) -c $< -o $@
build/coupling_cpu: build/coupling.o build/cpu.o build/wide_cpu.o
	$(HOST) -fopenmp $^ -o $@
build/coupling_gpu$(ARCH): build/coupling.o build/transport$(ARCH).o build/wide$(ARCH).o
	$(NVCC) -std=c++17 -ccbin $(HOST) -Xcompiler -fopenmp $^ -o $@ -lcufft -lcublas
build/batches.o: TestBatches.cpp Transport.h | verify
	$(HOST) $(CFLAGS_HOST) -c $< -o $@
build/batches_gpu$(ARCH): build/batches.o build/transport$(ARCH).o build/wide$(ARCH).o
	$(NVCC) -std=c++17 -ccbin $(HOST) -Xcompiler -fopenmp $^ -o $@ -lcufft -lcublas
build/phase_gpu$(ARCH).o: TestPhaseGpu.cpp Transport.h | verify
	$(HOST) $(CFLAGS_HOST) -c $< -o $@
build/test_phase_gpu$(ARCH): build/phase_gpu$(ARCH).o build/transport$(ARCH).o build/wide$(ARCH).o
	$(NVCC) -std=c++17 -ccbin $(HOST) -Xcompiler -fopenmp $^ -o $@ -lcufft -lcublas
test-gpu: cuda build/coupling_gpu$(ARCH) build/batches_gpu$(ARCH) build/test_phase_gpu$(ARCH)
	./build/coupling_gpu$(ARCH)
	./build/batches_gpu$(ARCH)
	./build/test_phase_gpu$(ARCH)
	python3 test_prism.py bin/mbs_prism_fem_sm$(ARCH) cuda
build/test_orbit: TestOrbit.cpp $(TRANSPORT_INPUTS) | verify
	$(HOST) $(CFLAGS_HOST) -Ibuild/fem/src $< -o $@
build/test_facet_bin: TestFacetBin.cpp $(TRANSPORT_INPUTS) | verify
	$(HOST) $(CFLAGS_HOST) -Ibuild/fem/src $< -o $@
build/patch_cpu.o: $(TRANSPORT_INPUTS) | verify
	$(HOST) $(CFLAGS_HOST) -DMBS_TEST_SMALL_PATCH -Ibuild/fem/src -x c++ -c $< -o $@
build/test_patch: TestPatch.cpp build/patch_cpu.o build/wide_cpu.o
	$(HOST) $(CFLAGS_HOST) $^ -o $@
build/test_basal: TestBasal.cpp $(TRANSPORT_INPUTS) | verify
	$(HOST) $(CFLAGS_HOST) -Ibuild/fem/src $< -o $@
build/test_progress: TestProgress.cpp Publish.h Control.h Diagnostics.h Transport.h | verify
	$(HOST) $(CFLAGS_HOST) $< -o $@
test: cpu build/test_depth build/test_angular build/test_rank_arc build/test_phase_arc build/coupling_cpu build/test_facet_bin build/test_patch build/test_basal build/test_progress build/test_orbit
	./build/test_orbit
	./build/test_phase_arc
	./build/test_rank_arc
	./build/test_angular
	./build/test_basal
	./build/test_facet_bin
	OMP_NUM_THREADS=3 ./build/test_patch
	OMP_NUM_THREADS=3 ./build/coupling_cpu cpu
	./build/test_depth
	python3 test_prism.py bin/mbs_prism_fem_cpu cpu build/test_progress

.PHONY: far-cpu far-cuda
far-cpu: bin/mbs_prism_depth_cpu
far-cuda: bin/mbs_prism_depth_sm$(ARCH)
build/far.o: FarDepth.cpp Diagnostics.h Transport.h | verify
	$(HOST) $(CFLAGS_HOST) -c $< -o $@
bin/mbs_prism_depth_cpu: build/far.o build/cpu.o build/wide_cpu.o
	$(HOST) -fopenmp $^ -o $@
bin/mbs_prism_depth_sm$(ARCH): build/far.o build/transport$(ARCH).o build/wide$(ARCH).o
	$(NVCC) -std=c++17 -ccbin $(HOST) -Xcompiler -fopenmp $^ -o $@ -lcufft -lcublas

.PHONY: test-far test-far-gpu
test-far: cpu far-cpu
	OMP_NUM_THREADS=3 python3 test_check_return.py bin/mbs_prism_fem_cpu bin/mbs_prism_depth_cpu cpu
test-far-gpu: cuda far-cuda
	OMP_NUM_THREADS=3 python3 test_check_return.py bin/mbs_prism_fem_sm$(ARCH) bin/mbs_prism_depth_sm$(ARCH) cuda

.PHONY: test-ice test-order test-order-gpu
test-ice: cpu
	OMP_NUM_THREADS=3 python3 test_ice.py bin/mbs_prism_fem_cpu cpu
test-order: cpu
	OMP_NUM_THREADS=3 python3 test_order.py bin/mbs_prism_fem_cpu cpu
test-order-gpu: cuda
	OMP_NUM_THREADS=3 python3 test_order.py bin/mbs_prism_fem_sm$(ARCH) cuda
