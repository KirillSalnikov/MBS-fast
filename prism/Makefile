# Optional accelerator for coherent solid columns. The standard solver has no FEM dependency.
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
.PHONY: cuda cpu verify test
cuda: bin/mbs_prism_fem_sm$(ARCH)
cpu: bin/mbs_prism_fem_cpu
verify:
	mkdir -p build bin
	python3 prepare.py "$(FEM_DIR)" build/fem
build/main-$(REV).o: Controller.cpp Publish.h Control.h Diagnostics.h Transport.h | verify
	$(HOST) $(CFLAGS_HOST) $(TAG) -c $< -o $@
build/cpu.o: Transport.cu Transport.h fem-source.sha256 prepare.py overlay.py Loss.h | verify
	$(HOST) $(CFLAGS_HOST) -Ibuild/fem/src -x c++ -c $< -o $@
build/transport%.o: Transport.cu Transport.h fem-source.sha256 prepare.py overlay.py Loss.h | verify
	$(NVCC) -x cu -Ibuild/fem/src $(GPUFLAGS) -arch=sm_$* -ccbin $(HOST) -Xcompiler -fopenmp -c $< -o $@
bin/mbs_prism_fem_cpu: $(OBJS) build/cpu.o
	$(HOST) -fopenmp $^ -o $@
bin/mbs_prism_fem_sm$(ARCH): $(OBJS) build/transport$(ARCH).o
	$(NVCC) -std=c++17 -ccbin $(HOST) -Xcompiler -fopenmp $^ -o $@ -lcufft -lcublas
build/test_depth: TestDepth.cpp Control.h Diagnostics.h Transport.h | verify
	$(HOST) $(CFLAGS_HOST) $< -o $@
test: cpu build/test_depth
	./build/test_depth
	python3 test_prism.py bin/mbs_prism_fem_cpu cpu
