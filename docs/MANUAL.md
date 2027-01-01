# MBS-fast Manual

**Start with fullauto:** [minimal commands](../README.md), [controller, Sobol and analytic mathematics](FULLAUTO.md). The fullauto guide describes the current automatic policy; the sections below retain the detailed physics and manual-mode reference.


MBS-fast computes light scattering by non-spherical particles with geometrical ray tracing plus Physical Optics (PO) diffraction. The code is optimized for CPU OpenMP/MPI runs and CUDA GPU diffraction runs. This manual describes the current command line interface, build targets, grids, multi-GPU scans, and the main diffraction/Jones/Mueller formulas used by the implementation.

## Contents

| Section | What it covers |
|---|---|
| [Build](#build) | CPU, GPU, precision variants, EPYC Zen targets, AVX2/AVX-512 |
| [Quick runs](#quick-runs) | Minimal CPU/GPU examples |
| [T-matrix mode](#t-matrix-mode) | Build, parameters, orientation mean, SSD storage |
| [Physical model](#physical-model) | Ray tracing, Jones dyads, diffraction integral, Mueller conversion |
| [Particles and sizes](#particles-and-sizes) | `-p`, `--pf`, `--rs`, `--k_eq`, refractive index |
| [Orientation grids](#orientation-grids) | `--oldauto`, `--random`, Sobol, Euler, pole shortcut |
| [Scattering grids](#scattering-grids) | `--grid`, `--tgrid`, `--nphi`, integration weights |
| [GPU and multi-GPU](#gpu-and-multi-gpu) | CUDA backend, FFT backend, size scans, device assignment |
| [All flags](#all-flags) | Every parsed CLI flag |
| [Environment variables](#environment-variables) | Production and diagnostic environment controls |
| [Output](#output) | `.dat` layout and common diagnostics |

## Build

### Requirements

| Component | Required for | Notes |
|---|---|---|
| GCC >= 9 or Clang >= 14 | CPU and host CUDA code | GCC is the normal path on EPYC |
| OpenMP | CPU parallelism | GCC links with `libgomp` |
| MPI | `cpu/` split build | `mpicxx` is used when available |
| CUDA toolkit | `gpu/` split build | `nvcc`, `libcudart`, `libcufft` |
| NVIDIA driver | GPU runs | Must support the requested `sm_XX` binary |

The split build is the recommended build path. CPU objects are kept under `cpu/build/`; CUDA objects are kept under `gpu/build/`. The shared physics code remains in `src/`.

### CPU build

```bash
# MPI + OpenMP CPU binary
make -C cpu -j

# Run one MPI rank with 64 OpenMP threads
OMP_NUM_THREADS=64 cpu/bin/mbs_po_mpi --po -p 1 125.9 78.09 \
    --ri 1.3116 0 -w 0.532 -n 12 --oldauto 2 \
    --grid 0 180 600 180 --threads 64 --close -o out_cpu

# Run four MPI ranks, each with 16 OpenMP threads
mpirun -np 4 cpu/bin/mbs_po_mpi --po -p 1 125.9 78.09 \
    --ri 1.3116 0 -w 0.532 -n 12 --oldauto 2 \
    --grid 0 180 600 180 --threads 16 --close -o out_cpu_mpi
```

Debug help build:

```bash
make -C cpu debug
cpu/bin/mbs_po_mpi_debug --help-debug
```

### GPU build

```bash
# Default/reference GPU binary: FP64 with precise math
PATH=/usr/local/cuda/bin:$PATH make -C gpu -j

# Explicit variants
make -C gpu fp32      -j   # gpu/bin/mbs_po_gpu_float
make -C gpu fp32_consumer -j # gpu/bin/mbs_po_gpu_float_consumer
make -C gpu fp32_reduced -j  # gpu/bin/mbs_po_gpu_float_reduced
make -C gpu fp64      -j   # gpu/bin/mbs_po_gpu_double
make -C gpu fp32_fast -j   # gpu/bin/mbs_po_gpu_float_fast
make -C gpu fp64_fast -j   # gpu/bin/mbs_po_gpu_double_fast
```

`gpu/Makefile` also works when `nvcc` is not in `PATH`: it uses
`$CUDA_PATH/bin/nvcc` (default `CUDA_PATH=/usr/local/cuda`). It reads the host
GCC limit from the installed CUDA headers and selects the newest compatible
versioned compiler, such as `g++-13` for CUDA 12.6. Override the detection with
`CUDA_HOST_CXX=/path/to/g++` when needed. On distributions whose default GCC is
newer than the CUDA limit, install a supported version alongside the system
compiler; changing the system-wide GCC alternative is not required.

| Target | Binary | CUDA precision | Fast math | Typical use |
|---|---|---:|---:|---|
| `make -C gpu` or `make -C gpu fp64` | `gpu/bin/mbs_po_gpu_double` | FP64 | no | Numerical reference and production default |
| `make -C gpu fp32` | `gpu/bin/mbs_po_gpu_float` | FP32 | no | Calibrated FP32 throughput |
| `make -C gpu fp32_consumer` | `gpu/bin/mbs_po_gpu_float_consumer` | FP32 | no | Consumer GPU throughput with FP32 phase trigonometry |
| `make -C gpu fp32_reduced` | `gpu/bin/mbs_po_gpu_float_reduced` | FP32 | no | FP64 phase construction and range reduction, then FP32 trigonometry |
| `make -C gpu fp32_fast` | `gpu/bin/mbs_po_gpu_float_fast` | FP32 | yes | Experimental fast math; benchmark and validate first |
| `make -C gpu fp64_fast` | `gpu/bin/mbs_po_gpu_double_fast` | FP64 | yes | FP64 throughput after validation |
| `make -C gpu double_debug` | `gpu/bin/mbs_po_gpu_double_debug` | FP64 | yes | Debug help and diagnostics |

`GPU_PHASE_TRIG=precise|consumer|reduced` is the underlying build variable. The
`consumer` value is accepted only with FP32 storage, uses a separate object
directory, and never enables `--use_fast_math` implicitly. The supported
shortcut is `make -C gpu fp32_consumer -j`; direct variable use is intended for
packaging and CI. Run `make test_cuda_consumer` on the target GPU after build.

The `reduced` profile keeps the same FP64 phase construction as precise FP32.
For phase magnitudes up to 2^20 radians, it subtracts an integer number of
periods using two FP64 fused operations, then evaluates `sincosf` on the small
remaining argument. Larger or nonfinite arguments use the original FP64
trigonometry. This avoids rounding a large phase to FP32 before reduction.
Polygons with an edge phase increment below 0.125 radians also retain FP64
phasors, because subtracting nearly equal endpoint values amplifies rounding.
It does not enable whole-kernel fast math or change beam geometry, reflection
depth, cutoffs, or orientation sampling. Build it for an RTX 3080 Ti with
`make -C gpu fp32_reduced GPU_ARCH=86 -j`. The resulting binary accepts the same
`--fullauto` commands and reports `phase-trig-reduced-fp32` in `--version`.
Each precision profile has its own object directory. Resume a checkpoint with
its original binary; a different profile belongs in a new output directory.

FP32 applies to diffraction-beam storage, Jones sums, and Mueller output.
Visibility/topology tracing, optical paths, absorption, cancellation-prone
polygon moments, and the common beam-centre phase remain FP64. The precise
FP32 binary constructs and evaluates vertex phases in FP64. The consumer
binary forms their coordinate-dependent part in FP32 and uses `sincosf`, while
adding the FP64 centre phase only at the final argument. `--version` reports both the phase-build
and phase-trigonometry precision, the math profile, and target architecture.
Verify every rebuilt binary before starting a queue:

```bash
gpu/bin/mbs_po_gpu_double --version  # fp64-diffraction-storage ... precise-math
gpu/bin/mbs_po_gpu_float --version   # fp32-diffraction-storage ... precise-math
gpu/bin/mbs_po_gpu_float_consumer --version  # phase-build-mixed phase-trig-fp32
```

CUDA host compilation requires exactly one FP32/FP64 profile. A binary that
reports `unknown-precision` is stale or was built outside the supported build
profiles and must not be used for production calculations.

On an RTX 3080 Ti, a representative non-convex test (`L=20 um`, absorbing
material, 192 symmetry-reduced SO(3) samples, `N_phi=288`, `N_theta=144`) gave
the following median wall times over three runs:

| Profile | Median time | Speed relative to FP64 | Global Mueller weighted L2 vs FP64 | M11 weighted L2 vs FP64 |
|---|---:|---:|---:|---:|
| Precise FP64 | 8.56 s | 1.00x | reference | reference |
| Precise mixed FP32 | 5.76 s | 1.49x | `5.68e-8` | `4.69e-8` |
| Consumer FP32 phase trigonometry | 3.25 s | 2.63x | `2.82e-7` | `2.73e-7` |

Consumer FP32 was 1.77x faster than precise mixed FP32 in that calibration. Across convex,
concave, absorbing, nonabsorbing, `L=5...500 um`, and 8--20-reflection probes,
the largest side/back M11 L2 error was `8.4e-5`; one weak off-diagonal element
reached `5.3e-3`. Whole-kernel fast math is not selected automatically because
it was about 9% slower than the consumer profile in this check and has a larger
problem-dependent risk for narrow interference structure. FP64 remains the
default and required reference for a new particle, refractive index, size, or
sampling regime.

The large-particle fullauto audit of 2026-10-14 found a 4.94% maximum
pointwise change, scaled by local M11, for the consumer profile on the
794.3 um prism (0--25 degrees), despite a small global L2 change. It therefore
failed the 2% workload requirement. Use the separately validated `reduced`
profile for these RTX workloads. A good global L2 score alone does not
establish pointwise accuracy, and fullauto orientation statistics do not
replace a numerical-precision comparison on identical samples.

The mixed phase-build optimization was also checked independently on an RTX
3080 Ti with hexagonal, concave, aggregate, and bullet-rosette particles up to
`L=1000 um`. It reduced diffraction-kernel time by 4.6--8.3% and complete GPU
diffraction time by 4.4--7.9% relative to FP64 phase construction with the same
consumer `sincosf`. The largest global Mueller change was `4.3e-8`; the largest
relative change at exactly 180 degrees was `3.7e-5`. Building the complete
phase in FP32 was faster, but was rejected because its 180-degree error reached
0.68% for the bullet rosette.

The GPU split build enables CUDA diffraction by default. `--gpu` is accepted but optional. Use `--cpu` only when you deliberately want the CPU diffraction backend from a GPU-capable binary.

The Makefile detects the GPU compute capability with `nvidia-smi`. Override when needed:

```bash
# Ampere, e.g. RTX 3080 Ti: calibrated mixed FP32
make -C gpu fp32_consumer -j GPU_ARCH=86

# Ada, e.g. RTX 4070: start with precise mixed FP32
make -C gpu fp32 -j GPU_ARCH=89
```

### EPYC Zen5, AVX-512, and AVX2

`scripts/detect_arch_flags.sh` is used by the Makefiles through `ARCH_FLAGS`. On a native machine, the safest high-performance option is usually:

```bash
make -C cpu clean
make -C cpu -j ARCH_FLAGS="-march=native -mtune=native"

make -C gpu clean
make -C gpu double_fast -j ARCH_FLAGS="-march=native -mtune=native"
```

For named AMD targets:

| CPU target | GCC/Clang flags | Notes |
|---|---|---|
| EPYC Zen2 | `ARCH_FLAGS="-march=znver2 -mtune=znver2"` | AVX2/FMA path |
| EPYC Zen3 | `ARCH_FLAGS="-march=znver3 -mtune=znver3"` | AVX2/FMA path |
| EPYC Zen4 | `ARCH_FLAGS="-march=znver4 -mtune=znver4"` | AVX-512 capable on GCC versions that support it |
| EPYC Zen5 | `ARCH_FLAGS="-march=znver5 -mtune=znver5"` | Use with a compiler that knows `znver5` |
| Portable AVX2 | `ARCH_FLAGS="-O3 -mavx2 -mfma"` | Runs on AVX2 machines |
| Explicit AVX-512 | `ARCH_FLAGS="-O3 -mavx512f -mavx512dq -mavx512cd -mavx512bw -mavx512vl"` | Use only on machines that support these flags |

There is no GCC/Clang option named `AVX12`. If the intended target is Zen5 with AVX-512, use `-march=znver5` when the compiler supports it. If the compiler is older, either upgrade GCC/Clang or use the explicit AVX-512 flags above after checking `lscpu | grep avx512`.

### Legacy root Makefile

The root `Makefile` still exists for compatibility:

```bash
make                         # bin/mbs_po, CPU
make gpu_double_fast         # delegates to gpu/double_fast
make gpu_float_fast          # delegates to gpu/float_fast
make USE_CUDA=1              # legacy single-tree CUDA build
```

Prefer the split `cpu/` and `gpu/` builds for normal work.

## Quick runs

### First calculation: one command

A hexagonal column with axial length 5 µm and basal diameter 2 µm, wavelength
0.532 µm, real refractive index 1.3116 and a 2% target:

```bash
cpu/bin/mbs_po_mpi --method po --backend cpu \
  --particle 1 5 2 --ri 1.3116 0 --wavelength-um 0.532 \
  --fullauto 0.02 --output results/column_5um
```

`--particle 1 L D` describes a regular hexagonal column. These are its axial
length and basal diameter, not an imposed maximum vertex-to-vertex size.
Use `--particle-file` and `--resize-dmax-um` to scale an imported particle by Dmax:

```bash
cpu/bin/mbs_po_mpi --method po --backend cpu \
  --particle-file examples/cube.particle --resize-dmax-um 5 \
  --ri 1.3116 0 --wavelength-um 0.532 \
  --fullauto 0.02 --output results/file_particle_5um
```

All geometric lengths must use the same units as the wavelength. Imported
symmetry declarations are not trusted automatically: fullauto starts from the
full orientation domain and verifies supported reductions.

### GPU and forward/backward cones

```bash
# Forward cone, one visible GPU.
CUDA_VISIBLE_DEVICES=0 gpu/bin/mbs_po_gpu_double \
  --method po --backend cuda --particle 1 100 50 \
  --ri 1.3116 0 --wavelength-um 0.532 \
  --fullauto 0.02 --fullauto-theta-range 0 25 \
  --output results/column_100um_forward

# Backward cone, two GPUs sharing a controller and saved work.
CUDA_VISIBLE_DEVICES=0,1 gpu/bin/mbs_po_gpu_double \
  --method po --backend cuda --particle 1 100 50 \
  --ri 1.3116 0 --wavelength-um 0.532 \
  --fullauto 0.02 --fullauto-theta-range 170 180 \
  --fullauto-gpus 0,1 --output results/column_100um_backward
```

GPU numbers are relative to `CUDA_VISIBLE_DEVICES`. Each output directory must
have one controller. Do not start two controllers on the same checkpoint.
A cone calculation does not supply full-sphere scattering integrals.


## T-matrix mode

Choose `--tmatrix` for a reusable coherent physical-optics scattering operator and its uniform orientation mean. Choose `--fullauto EPS` for automatic sampling with a numerical tolerance. The modes have separate command lines.

For dense T-matrices of particle types 1 and 10, both backends support `--diffraction surface` (default), `surface-strict` and `surface-paired`, with optional `--outgoing-eps`. The paired model requires a real refractive index of at least one and depth 1–30. Tracing and path pairing run on the host. CUDA accelerates diffraction and projection. The volume and Fresnel models require the CPU backend. See the [Russian guide to reciprocal paths](surface_paired_ru/) for examples, accuracy checks and timing data.

### Build and run

Use Linux, Python 3.10+, NumPy and SciPy 1.15+. The CUDA backend needs CUDA 12 with `libcudart.so.12` and CUDA-enabled PyTorch. Compressed streaming also needs `libzstd.so.1`. Build either target from the repository root. Set `GPU_ARCH` for your card, here 86 for RTX 3090 Ti.

```bash
make tmatrix-cpu -j8
cpu/bin/mbs_po_mpi --tmatrix --ka 20 --threads 8 --output results/T20

make tmatrix-gpu GPU_ARCH=86 -j8
gpu/bin/mbs_po_gpu_float_ds_contour --tmatrix --ka 40 --output results/T40
```

Put `--tmatrix` first. Use a single process and keep the executable in its build tree. It starts the Python driver and native worker in `experiments/po_tmatrix`. Run `--tmatrix --help` for flags. Add `--dry-run` to see the grids and the raw block size `T_bytes` without allocating or writing the matrix. Allow additional space for workspace, metadata and averaging.

### Physical inputs and grids

Dense mode projects the coherent physical-optics field of a homogeneous faceted particle. One trace handles both polarizations. The SciIce column is the default. Use `--symmetry auto` for the reductions below or `--symmetry none` for a full-sphere check on the same grid.

| Geometry | Applied symmetry | Fraction of incidences | T.npz blocks |
|---|---|---:|---:|
| Prism `--particle 1 H D`, droxtal `4 R`, hollow prism `10 H D angle` | $D_{6h}$ | 1/24 | 8 |
| Bullet `--particle 2 H D` | $C_{6v}$, both hemispheres | 1/12 | 4 |
| Rosette `3 H D [cap height]`, aggregates `12 H D 2` and `999 scale` | Full sphere | 1 | 1 |
| Closed MBS geometry `--particle-file FILE` or `--symmetry none` | Full sphere | 1 | 1 |

Type 3 accepts `--rosette-joined`. The type 10 angle in degrees must be below $\arctan(H/D)$. A positive volume is required. Check `--dry-run` before allocating. At the same orders the bullet blocks need about twice the prism storage and a full block about 18 times as much. CUDA delegates apertures of 32 or more vertices to the CPU and adds the complex fields before averaging.

```bash
gpu/bin/mbs_po_gpu_float_ds_contour --tmatrix --ka 20 --particle 2 1.3 1 \
  --ri 1.3116 0.025 --abs-points all --output results/bullet20
```

Use one passive relative index $m=n+i\kappa$ throughout the particle, with $n>0$ and $\kappa\ge 0$. An exact match (`--ri 1 0`) gives zero scattering. Gain, layers and anisotropic media are unsupported. For strong absorption check sensitivity to the number of absorption points. Even a converged expansion retains the physical-optics approximation.

| Options | Meaning |
|---|---|
| `--ka X` or `--k-eq X` | Required size $X=2\pi r_{eq}/\lambda$, with equal-volume radius $r_{eq}$. |
| `--particle 1 H D` | Ratio of height to vertex diameter, rescaled to the requested size. Default `1 1 0.7`. |
| `--ri N KAPPA`, `--wavelength-um W` | Relative index and wavelength in the medium in micrometres. Defaults `1.3116 0` and `0.532`. |
| `--abs-points N` or `--abs-points all` | Absorption samples per aperture. Default 1 at the centroid. Use `all` for all available points. |
| `--depth N` or `--max-reflections N` | Reflection depth, default 8. |
| `--backend cpu` or `--backend cuda`, `--threads N` | Defaults to the binary backend. Build the matching worker for an override. Tracing uses `OMP_NUM_THREADS` or 8 by default. |
| `--lin`, `--lout` | Incident and outgoing vector spherical harmonic orders. |
| `--nt`, `--nphi`, `--nout` | Incident polar and azimuth counts, then outgoing polar count. The outgoing azimuth count is `2*nout`. |

The initial grids come from independent reference runs. For intermediate sizes the next larger row supplies the defaults. Above 80 specify all five values in dense mode. The incident orders reflect the individual tests and can vary nonmonotonically.

| Upper ka | lin | lout | nt | nphi | nout |
|---:|---:|---:|---:|---:|---:|
| 10 | 160 | 20 | 256 | 516 | 26 |
| 20 | 120 | 38 | 216 | 432 | 43 |
| 20, bullet only for 10 < ka ≤ 20 | 180 | 50 | 280 | 564 | 58 |
| 40 | 232 | 72 | 300 | 600 | 76 |
| 80 | 296 | 132 | 360 | 720 | 140 |

Use `3 <= lout <= lin < nt`, even `nt`, `nphi > 2*lin` (divisible by 12 for reduced sectors), and `nout > lout`. Check harmonic orders, quadrature and reflection depth separately. The presets come from column runs. Repeat these checks when changing geometry or index. This mode does not certify a tolerance.

### Hybrid apertures on CUDA

`--ray-model auto` is the default in dense and streamed T-matrix runs.
It selects the hybrid for D6h columns with vertex diameter `D/H = 0.7`,
real index 1.3116 and `20 <= ka <= 200`. The solid column (type 1) uses
`sinc` at depth 8 or 34. The hollow column (type 10, `mu = 0.8`) uses
`gaussian` at depth 8. The reference hollow geometry is
`--particle 10 1 0.7 48.81407483429036`. The surface law, automatic symmetry,
the full detector grid and `--beam-importance` at most 1e-8 are required
for automatic selection. All other automatic runs use the original field.

| Option | Effect |
|---|---|
| `--ray-model po` | Evaluate every retained aperture with the original PO integral. |
| `--ray-model hybrid` | Force moment packets for weak beams on CUDA, including other type 1 or 10 columns with real index at least 1. Check the approximation there. |
| `--po-percent P` or `--po-power F` | Set a percentage in [0,100] or a fraction in [0,1]. For example, 99.9 and 0.999 select the same budget. With `auto` either option requests hybrid mode. |
| `--packet-profile sinc` | Use the Fourier transform of a rectangle with the same centroid and covariance as each weak aperture. |
| `--packet-profile gaussian` | Use a Gaussian with the same centroid and covariance. Setting a profile requests hybrid mode. |
| `--ray-model go-packet` | Experimental circular ray profile. With no power setting this also approximates the shadow. A power setting restores full PO for the shadow and the selected beams. |

At each incidence the hybrid always keeps the complete shadow in PO. It
ranks the remaining beams by their geometric power before interference.
The retained fraction defaults to 99.5% at ka = 20, 99.8% for 20 < ka <= 40
and 99.9% for 40 < ka <= 200. Explicit hybrid runs outside the reference
columns start at 99.9%. Zero reserves PO for the shadow and exceptional
polygons. A budget of 100% runs full PO. One complex field per polarization
enters the existing projection and orientation mean. `--hybrid EPS` below
controls a separate sampling procedure. Packet fields cannot be combined
with that procedure, `--outgoing-eps` or another diffraction law. FullAuto
and CPU scattering are unchanged.

For the hollow column at $ka=200$ on the default SSD grid, the full PO
build took 200.58 s on one RTX 3090 Ti. Each run used
`--depth 8 --passes 1 --threads 16` and excluded orientation averaging.

| Threshold | Build, s | Speedup | Relative complex T-matrix difference, % |
|---|---:|---:|---:|
| `--po-percent 99.8` | 74.28 | 2.70× | 1.350 |
| `--po-percent 99.9` | 78.73 | 2.55× | 0.985 |
| `--po-percent 99.95` | 87.20 | 2.30× | 0.741 |

Of these three settings, the automatic 99.9% budget was the fastest
within 1% in Frobenius norm. Use 99.95% for additional margin on this case.

New streams for the reference hollow column in this range start at depth 8
for both models. Other streams retain the depth 34 default. To reproduce a
different depth, pass `--depth N`. Check depth convergence separately.
`--dry-run` shows the selected field. Dense jobs record it in `run.json`.
The stream recipe in `stream.json` preserves the actual method and depth
on resume, including legacy jobs with no ray options. Use another output
directory to change the method or budget.

```bash
exe=gpu/bin/mbs_po_gpu_float_ds_contour
$exe --tmatrix --ka 40 --output results/auto40
$exe --tmatrix --ka 40 --ray-model po --output results/po40
python3 experiments/po_tmatrix/compare_t.py results/po40 results/auto40
```

The comparison reports $100\|T_{\rm trial}-T_{\rm PO}\|_F/\|T_{\rm PO}\|_F$
for complex D6h matrices on matching grids. It accepts two dense archives
(including `--compact-mirror`) or two completed SSD sector directories.
Use `--workers 1` to reduce host memory during SSD comparison. A 1% matrix
difference does not certify 1% at each angle, convergence in order or
agreement with an exact electromagnetic solution. [Benchmarks and formulas](../experiments/po_tmatrix/README.md#hybrid-apertures).

### Output and memory

A new `--output DIR` receives the blocks `T.npz`, settings and times `run.json`, and `mueller.csv`. The CSV lists the angle from 0 to 180 degrees in one-degree steps and M11, M12, M21, M22, M33, M34, M43 and M44 in µm²/sr. Full-sphere runs report all 16 entries in row-major order. Reciprocity relations are not imposed on these entries. The CPU stores `complex128` and CUDA stores `complex64`.

- `--compact-mirror` writes lossless D6h or C6v panels. The dry run reports `T_mirror_payload_bytes` before the mode table, headers and roundoff corrections. In `run.json`, `T_file_bytes` gives the file size and `T_bytes` still counts the full in-memory blocks. Construction still allocates those blocks. [Read or apply the saved panels](../experiments/po_tmatrix/README.md#compact-mirror). This option is incompatible with `--stream`, `--hybrid`, `--pilot`, `--mean-only` and geometries without a vertical mirror.
- `--build-only` saves the matrix and skips averaging. `--mean-only` computes the mean and skips the matrix file. Both allocate the full matrix.
- CUDA uses `--batch 64` incidences and `--chunk 1536` directions per averaging batch. Reduce them to save workspace. `--pilot N` processes the first N incidences for timing, allocating full blocks and writing neither matrix nor mean.
- The uniform SO(3) mean integrates the scattering-plane rotation analytically by matching Fourier orders. The other angles use quadrature exact for the finite expansion. Truncation and physical-optics errors remain.

### Hybrid orientation mean

Build `make tmatrix-cpu -j8` even when using CUDA for the control matrix.
Use a new output directory for each run.

```bash
cpu/bin/mbs_po_mpi --tmatrix --ka 20 --depth 8 --hybrid .01 \
  --pilot-per-seed 64 --max-per-seed 2048 --replicas 8 --rolls 4 \
  --hybrid-seed 84415 --threads 13 --output results/H20
```

This separate coherent PO mode uses a finite-band T-matrix with a known
orientation mean as a control variate. For each of 181 angles it adds the
sample mean of **direct minus synthesized Mueller matrices** evaluated on
identical orientations. It uses scrambled Sobol sampling and pointwise
Student and Fieller intervals as in FullAuto. It keeps the chosen reflection
depth fixed and evaluates all requested angles directly. The `--fullauto`
controller and the SSD matrix builder have separate entry points.

- `--hybrid EPS` sets a statistical target, as a fraction of M11 for entries
  and an absolute tolerance for ratios to M11. No simultaneous coverage,
  convergence in tracing depth or agreement with Maxwell theory is implied.
- `--control-depth` defaults to the smaller of 8 and the target depth.
  The first pilot tries 70% of the requested orders with a reduced grid,
  then the requested settings if the forecast exceeds the budget. The
  selected matrix is saved under `control/` unless `--mean-only` is set.
  Alternatively use `--control-from DIR` with `run.json` and `T.npz` instead
  of grid flags. The matrix must fit in host memory. CUDA builds the
  control and averages it. CPU workers evaluate the paired samples.
- `--replicas` (8) and `--hybrid-seed` (71031) set the number of independent
  scrambles per stage and the first seed. `--rolls` (1 to 64, default 1)
  shares each trace across uniformly spaced planes with a random shift.
  `--pilot-per-seed` (32) and `--max-per-seed` (512) are powers of two.
  The latter limits incidences per scramble per production pass. A second
  independent pass replaces unresolved angles below the cap. Each look
  uses 97.5% pointwise intervals to account for the two possible looks.
- Check `run.json`, `allocation.csv`, `half_width95.csv` and
  `ratio_width95.csv`. Exit code 3 means at least one angle remained
  unresolved. The output is then `mueller_partial.csv` instead of `mueller.csv`.
  `replicas.npz` records pilot and final replicates.
- On a convex column, `--backend cpu --depth-pair d --depth D` with
  `0 <= d < D` computes only the paired direct difference at two depths.
  `--beam-importance` sets the direct relative cutoff, default 0. Depths above
  30 require a nonabsorbing column. This diagnostic can run alongside a
  streamed calculation without loading its matrix. `delta.csv` contains
  the change and the confidence scale uses the observed deeper M11.
  It cannot test the matrix orders or the omitted tail beyond D.

### CUDA and SSD streaming

`--stream` supports all the shapes above on CUDA. The prism, droxtal and hollow prism use $D_{6h}$. Bullets use $C_{6v}$ with both incident hemispheres and cross-parity coupling. Other shapes and `--symmetry none` keep all signed azimuth differences and all 16 Mueller elements. These cases may require much more space. The default `--max-m` equals the output order outside $D_{6h}$. The same `--ri`, `--abs-points` and `--wavelength-um` apply. Start a new directory when changing the shape or optical parameters. It uses compressed spectral blocks, azimuth cutoff `--max-m` and a separate grid scaled from ka=400. Its default depth is 34. Estimate storage first.

```bash
exe=gpu/bin/mbs_po_gpu_float_ds_contour
$exe --tmatrix --stream --ka 400 --output results/S400
$exe --tmatrix --stream --ka 400 --output results/S400 --run
```

For the reference columns and depth settings above, the stream splits each
azimuth ring into balanced batches of up to 64 incidences. The worker's
Jones buffer is capped at 512 MiB by default. Allow additional memory for
the transforms and other workspaces. Other runs default to six incidences.
Set `--batch N` for a manual override. A restart reuses the saved batch.

Without `--run` the planner prints three disk scenarios. Repeat the same command with `--run` to resume. Keep the whole directory. `--passes` selects 1 to 8 passes. `--sector-ram-gib` budgets RAM for sector codes (24 GiB), and `--reserve-gib` sets the free disk reserve (33 GiB). More passes trade additional tracing for smaller temporary files. This format is separate from `T.npz`. Check order, cutoff and quantization errors independently.

If completed sectors compress well, add `--merge-remaining` to trace the field once for all unfinished sectors. Keep the original `--passes` value. This requires more disk space and GPU memory. Check the estimate without `--run`, then test a single ring with `--run --ring-limit 1`. Omit the merge flag to resume the original schedule.

The mean selects the number of polar nodes per scan from free host and GPU memory. A restart preserves the first saved block size. Use `--node-block N` to override it. A smaller block needs more scans. For multiple scans `--cache-mib N` caps decoded packets in host memory. The default is one eighth of available RAM, capped at 4096 MiB. Zero disables reuse. This budget is separate from the sector buffer and GPU tables. The counters under `cache_this_run` in `mean.json` count packet reads by the program, including reads served by the Linux page cache.

For large streamed matrices add `--compact-mean` to reuse symmetry in the spherical harmonics and rotation matrices. This frees GPU memory for larger blocks with the same quadrature nodes and weights. If all nodes already fit in a single scan, the default can be faster. The option affects only averaging. It works with existing sector files for any supported particle.

To read each packet once for multiple node blocks, combine `--band-window-mib N` with `--compact-mean`. The window uses up to N MiB in place of the usual band cache. Rebuild `po_cuda` to generate the incident harmonics in FP64 on the GPU, one node block at a time. With the CPU fallback, reserve extra host memory for all pending input tables. Leave room for decompression in both cases. Each window checkpoints partial covariances while preserving the original quadrature and expansion orders.

See the [implementation guide](../experiments/po_tmatrix/README.md) for formulas, compression controls, validation and file formats.

## Physical model

### Pipeline

| Stage | Main code path | Result |
|---|---|---|
| Particle setup | `src/particle`, `src/main.cpp` | Facets, normals, area, volume, symmetry |
| Geometrical tracing | `src/scattering`, `src/tracer`, `src/Splitting.cpp` | Output beams with direction, polygon, area, optical path, Jones matrix |
| PO diffraction | `HandlerPO::ApplyDiffraction*`, `Handler::DiffractIncline*`, CUDA equivalents | Far-field Jones amplitude per beam and direction |
| Coherent sum | `HandlerPO::AddToMueller`, GPU fused Mueller kernels | Sum Jones matrices over beams for one orientation |
| Mueller conversion | `src/math/Mueller.cpp` | 4x4 Mueller matrix |
| Orientation average | `HandlerPOTotal`, `TracerPOTotal` | Final randomly oriented Mueller matrix |

### Ray Jones matrices

Each traced beam carries a 2x2 complex Jones matrix `beam.J`. Refraction and reflection multiply it by Fresnel coefficients in `Splitting.cpp`. The two polarization channels are the local vertical/horizontal basis of the incident and outgoing ray.

The columns retain the two independent incident states; the rows resolve the
current local p/s field. Changing the transverse basis rotates both rows,
preserving the Cartesian electric field. CPU and CUDA compute the signed sine
directly from the direction and the cross product of the old and new bases,
including small rotations whose cosine rounds to +1 or -1.

For a beam with local Jones matrix

```text
J = [ Jvv  Jvh ]
    [ Jhv  Jhh ],
```

the code treats `J` as the coherent amplitude transform accumulated along the ray path. Cutoffs based on `|J|^2`, area, or `|J|^2*area` can remove weak beams before expensive diffraction.

### Dyadic rotation into the scattering basis

Before adding a beam to a detector direction, the beam-local Jones matrix must be expressed in the detector polarization basis. `HandlerPO::RotateJones` and `RotateJonesFast` build this 2x2 rotation/projection using dot products between:

| Vector | Meaning |
|---|---|
| `beam.Direction()` | Beam propagation direction after tracing |
| `direction` | Requested far-field scattering direction |
| `vf` | Forward reference direction |
| `info` polarization vectors | Precomputed beam polarization basis |

The optimized CPU and CUDA paths use the transversality of `vf` and
`vt = vf x direction` to avoid constructing the longitudinally projected
vectors. With `s = direction`, `X_T = n x D_T`, and `X_P = n x D_P`, the
rotation is evaluated directly as

```text
R_out = 0.5 * [ X_T*vt - N_T*vf,  X_P*vt - N_P*vf ]
              [ X_T*vf + N_T*vt,  X_P*vf + N_P*vt ]
```

where `*` denotes a dot product. The omitted term is parallel to `s`, while
both output basis vectors are perpendicular to `s`; therefore this is an
exact scalar-triple-product reduction, not a polarization approximation. It
removes two temporary vectors and their longitudinal projections from every
beam/detector-direction contribution.

The effective far-field Jones contribution has the structure used in `ApplyDiffractionFast`:

```text
J_beam(theta, phi) = F_edge(theta, phi) * R_out(theta, phi) * F_n(theta, phi)
```

where:

| Factor | Code | Meaning |
|---|---|---|
| `F_edge` | `DiffractInclineFast`, `DiffractIncline`, `DiffractInclineAbs` | Scalar Kirchhoff edge diffraction integral for the beam polygon |
| `R_out` | `RotateJones` or `KarczewskiJones` | Jones-basis rotation/projection from beam coordinates to scattering coordinates |
| `F_n` | `ComputeFnJones` | Fresnel/Jones correction for the beam normal and direction |

### Karczewski polarization flag

`--karczewski` replaces the default `RotateJones` basis projection with
`HandlerPO::KarczewskiJones`. It changes only the outgoing polarization
rotation/projection factor `R_out`; tracing, beam areas, optical paths,
Fresnel coefficients, diffraction amplitude, and the scattering grid are left
unchanged.

This flag is mainly a polarization-convention and validation tool, not a
universal accuracy switch. The current implementation is marked experimental
in the code because it follows the Karczewski aperture-frame matrix but does
not fully reproduce the whole GOAD coordinate pipeline. Use it when comparing
polarization-sensitive Mueller elements or when a reference calculation uses
the Karczewski convention.

The transverse norms in this branch are evaluated with `hypot`, and every
basis is validated before normalization. A degenerate pole configuration
falls back to the default `RotateJones`; a non-finite experimental result is
never accumulated into the Mueller matrix. This numerical safeguard does not
turn the incomplete GOAD convention implementation into a physical reference.

Expected behavior:

| Quantity | Expected effect |
|---|---|
| `M11` | Should stay unchanged. `M11 = 0.5 * ||J||_F^2`, and the Karczewski/default rotations preserve the same Frobenius norm. |
| `M12`, `M22` | Usually less sensitive than the lower polarization block, but can still shift if the reference basis convention differs. |
| `M33`, `M34`, `M44` | Can change noticeably because the Jones matrix structure in the scattering basis changes. |
| Integral quantities dominated by intensity | Should not be interpreted as improved just because `--karczewski` is enabled; check the Mueller elements directly. |

Practical rule: if only `M33/M34/M44` disagree while `M11` agrees, run the same
case with and without `--karczewski`. If `--karczewski` moves the result toward
the reference, the mismatch is likely a polarization-basis convention issue.
If `M11` changes, the difference is not explained by this flag and points to a
different geometry, diffraction, cutoff, or normalization problem.

### Kirchhoff diffraction integral

For each traced output beam the illuminated aperture is a polygon. The PO far field is evaluated by a boundary/edge form of the Kirchhoff integral. In code this lives in:

| Function | Use |
|---|---|
| `Handler::DiffractIncline` | CPU scalar non-absorbing edge integral |
| `Handler::DiffractInclineFast` | CPU optimized edge integral with precomputed edge data |
| `Handler::DiffractInclineAbs` | Absorbing variant |
| `GpuDiffraction.cu` kernels | CUDA implementation of the same aperture/edge calculation |

Conceptually the scalar diffraction factor is the aperture phase integral

```text
F(q) = integral_A exp(i k q.r) dA,
```

where `A` is the projected beam polygon, `k = 2*pi/lambda`, and `q` is the difference between the outgoing beam direction and the requested far-field direction. The implementation evaluates the polygon integral through its edges to avoid sampling the aperture area directly. For an edge from vertex `a` to `b`, the contribution is a stable complex exponential difference divided by the corresponding phase denominator; special small-denominator branches use sinc-like limits.

The GPU and CPU branches should use the same geometry, phase convention, and theta grid. Differences normally come from precision (`float` vs `double`), fast math, FFT interpolation, atomics/reduction order, and special pole or endpoint handling.

### Coherent and incoherent Mueller accumulation

Default PO mode is coherent per orientation:

```text
J_total(theta, phi) = sum_beams J_beam(theta, phi)
M(theta, phi)       = Mueller(J_total(theta, phi))
```

With `--incoh`, the conversion happens before beam summation:

```text
M(theta, phi) = sum_beams Mueller(J_beam(theta, phi))
```

The Jones-to-Mueller conversion is implemented in `src/math/Mueller.cpp`. For Jones elements `S1..S4`, the code computes the standard 4x4 real Mueller matrix from bilinear products such as `|S1|^2`, `|S2|^2`, `Re(S1 conj(S2))`, and `Im(S1 conj(S2))`.

The coherent sum is limited to ray paths of one particle at one fixed orientation. For an ensemble of randomly and independently oriented particles, the code first forms `Mueller(J_total)` for each orientation and then averages Mueller matrices with the orientation weights. Jones matrices from distinct orientations cannot be summed without particle positions and relative incident phases. The deprecated `--coherent-orientations` option is therefore disabled; its previous implementation was effectively the ordinary incoherent orientation average.

Consequently, this single-particle model does not reproduce coherent backscattering of a particulate medium caused by interference of reciprocal multiple-scattering paths between distinct particles. That problem requires a multi-particle solver with particle positions and inter-particle field propagation.

`--beam-cutoff*` and `--trace-cutoff*` remove amplitudes before coherent summation and can bias cross terms even when the removed intensities are small. Validate backscatter with a repeat using `--cutoff-profile safe` or `--cutoff-profile off`.

### Orientation averaging

For randomly oriented particles, each orientation produces a Mueller matrix on the scattering grid. `HandlerPOTotal` and `TracerPOTotal` average orientations with the beta/gamma weights selected by the orientation mode. At beta poles, `--pole` uses one gamma value because all gamma rotations are equivalent at the exact pole. In current code, `--pole` keeps beta endpoints instead of midpoint beta sampling, so the beta pole is actually present in the grid.

### Scattering-angle weights

Uniform theta grids output `Nth + 1` rows. `2pi*dcos` is the solid-angle ring weight assigned to the theta row:

```text
dOmega(theta_j) = 2*pi * (cos(theta_left) - cos(theta_right))
```

For endpoint rows the interval is half-width and clipped to the requested range. For a full `0..180` grid the sum of `2pi*dcos` over all rows is `4*pi`.

## Particles and sizes

| Flag | Arguments | Description |
|---|---:|---|
| `-p` | `TYPE L D [extra]` | Built-in particle. Exactly one of `-p` or `--pf` is required. |
| `--pf` | `FILE` | Load particle from file. |
| `--rs` | `SIZE` | Resize file particle to `Dmax = SIZE`. Mutually exclusive with `--k_eq`. |
| `--k_eq` | `X` | Resize so `k_eq = 2*pi*r_eq/lambda`. Requires wavelength. |
| `--ri` | `Re Im` | Complex refractive index. Absorption is enabled automatically when `Im != 0`, or explicitly with `--abs`. |
| `-w` | `LAMBDA` | Wavelength in micrometers. |
| `-n` | `N` | Maximum internal reflection/refraction depth. |

File coordinates and all internal tracing geometry are stored in double
precision. The loader translates coordinates relative to the
order-independent bounding-box centre and removes only scale-relative binary
serialization noise. A global translation changes only a common optical phase;
this canonical form preserves the Mueller matrix, small edges, and facet order
for files with large absolute coordinates.

Built-in particle types:

| Type | Shape | Parameters |
|---:|---|---|
| 1 | Hexagonal column/plate | `L D` |
| 2 | Single bullet | `L D`. Prismatic shaft length excluding the tip and diameter across opposite base vertices. |
| 3 | Bullet rosette | `L D [cap]`. Use `--rosette-joined` to place the six tips at the center. The default tip offset is 1 µm. `L` is the length of one prismatic shaft and `D` its diameter across opposite vertices. |
| 4 | Droxtal | `L D extra`, uses the extra shape parameter |
| 10 | Concave hexagonal | `L D concavity` |
| 12 | Hexagonal aggregate | `L D count` |
| 999 | Built-in aggregate | `extra` |

For a single bullet the pyramid height is `h = D √3 tan(62°) / 4` and the
total length is `L + h`. The origin lies halfway between the flat base and
the apex. The projected shadow plane passes through this origin. Its position
sets the phase of the shadow relative to the outgoing beams in coherent PO.
The native and paired solvers use the same centre. Orientation averaging
covers both hemispheres, with `--symmetry 1 6` (β from 0 to 180°, γ from
0 to 60°). Use the original binary to resume an older run centred on the
shaft. Start a calculation with the new centre in a separate directory.

Equivalent-size scaling:

```text
r_eq = (3 V / (4*pi))^(1/3)
k_eq = 2*pi*r_eq/lambda
scale = (k_eq_target * lambda / (2*pi)) / r_eq_original
```

## Orientation grids

For coherent physical optics, see [azimuth averaging](AZIMUTH_FOURIER_RU.md)
for the Fourier–Bessel mean on CPU, adaptive periodic quadrature on CUDA
and the per-angle work estimate for the sampled FullAuto rule.

| Mode | Arguments | Best use | Notes |
|---|---:|---|---|
| `--oldauto` | `DIV` | Production regular grid | Grid step follows diffraction-limited angular scale; common values are `2`, `4`, `8`. |
| `--random` | `Nb Ng` | Manual beta/gamma regular grid | Uses symmetry-reduced beta/gamma domain unless overridden. |
| `--fixed` | `BETA GAMMA` | Single-orientation debugging | Angles are degrees. |
| `--orientfile` | `FILE` | Reproducible custom orientations | One `beta_deg gamma_deg` pair in degrees per line. |
| `--sobol` | `N` | Quasi-random orientation average | Good convergence for broad scans. |
| `--sobol_seed` | `N S` | Seeded Sobol/Owen sequence | Useful for repeatable convergence checks. |
| `--sobol_ring` | `Nb Ng` | Sobol beta with uniform gamma rings | Hybrid orientation grid. |
| `--so3_quat` | `N` | Isotropic SO(3) average | Hammersley on the symmetry quotient; laboratory alpha is integrated by scattering phi. |
| `--so3_full_quat` | `N` | Independent SO(3) audit | Direct full-group Shoemake quaternions; deliberately ignores particle symmetry. |
| `--hammersley` | `N` | Low-discrepancy orientations | Debug/experimental. |
| `--lattice` | `N` | Rank-1 lattice orientations | Debug/experimental. |
| `--lattice_z` | `N Z` | Rank-1 lattice with explicit generator | Debug/experimental. |
| `--euler_quad` | `Nb Ng` | Gauss in cos(beta), periodic gamma | High-order quadrature. |
| `--euler_adapt` | `Nb NgMax` | Adaptive gamma count per beta ring | Reduces work near beta poles. |
| `--adaptive` | `EPS` | Adaptive Sobol count | Doubles orientations until relative convergence target. |
| `--auto` | `EPS` | Auto theta, phi, orientation count | Convenience mode. |
| `--autofull` | `EPS` | Auto `n`, theta, phi, orientations | Slower, more complete search. |
| `--oldautofull` | `EPS` | Autofull search with oldauto final grid | Useful when final regular grid is required. |

Orientation modifiers:

| Flag | Arguments | Description |
|---|---:|---|
| `--ring_points` | `N` | Points per diffraction ring for oldauto estimates; default `3`. |
| `--mirror_gamma` | none | For a verified reflection-symmetric particle, sample half the gamma range and restore the omitted Mueller contribution with Stokes parity. Supported by `--so3_quat`. |
| `--so3_mirror_audit` | none | With an even `--so3_quat N`, explicitly trace nested reflected pairs for a direct comparison with `N/2 --mirror_gamma`. Validation only. |
| `--sym` | `Sb Sg` | Override symmetry domain: beta range is `pi/Sb`, gamma range is `2*pi/Sg`. |
| `--b` | `B1 B2` | Manual beta range in degrees for `--random`. |
| `--g` | `G1 G2` | Manual gamma range in degrees for `--random`. |
| `--maxorient` | `N` | Maximum orientations for adaptive modes. |
| `--chunk` | `N` | Orientation/gamma chunk size. |
| `--coh_orient` | none | Disabled legacy mode; cross-orientation coherence is undefined without relative phases. |
| `--pole` | none | Use one gamma value at beta poles. Best with endpoint grids such as `--oldauto`. |
| `--owen_avg` | `K` | Average `K` nested Owen final seeds in `--autofull`; default can be controlled by environment. |
| `--owen_seeds` | `S...` | Explicit Owen seeds for `--autofull` final averaging. |

### Symmetry-reduced SO(3) quadrature

For an isotropic ensemble, the Haar measure in the program's Euler convention
is proportional to

```text
dR = sin(beta) d(beta) d(gamma) d(alpha).
```

`--so3-quaternion N` uses the particle's fundamental domain
`0 <= beta <= beta_sym`, `0 <= gamma < gamma_sym`. Point `i=0,...,N-1` is

```text
u_i = (i + 1/2) / N
v_i = radical_inverse_base_2(i)
beta_i  = acos(1 - (1 - cos(beta_sym)) u_i)
gamma_i = gamma_sym v_i
w_i = 1/N,  sum_i w_i = 1.
```

For a paired mirror validation, add `--so3-mirror-audit` to an even full count
and let `K=N/2`. The audit uses the same formulas with `i=0,...,K-1`, `u_i=(i+
1/2)/K`, and `gamma_i=(gamma_sym/2)v_i`, then explicitly traces both
`(beta_i,gamma_i)` and `(beta_i,gamma_sym-gamma_i)` with weight `1/N`. This
layout nests exactly with `--so3-quaternion K --mirror-gamma`. The modifier is
not a production quadrature rule and deliberately leaves the normal
full-domain Hammersley sequence unchanged.

Thus beta is uniform in `cos(beta)`, not in beta itself. `--sym Sb Sg`
overrides the fundamental domain with `beta_sym=pi/Sb` and
`gamma_sym=2*pi/Sg`; use this only for an actual symmetry of the particle.

With `--mirror-gamma`, the sampled range becomes
`0 <= gamma < gamma_sym/2`. The second half is restored before the alpha
quadrature as

```text
M_full(theta,phi) = [M_half(theta,phi)
                    + P M_half(theta,-phi) P] / 2,
P = diag(1,1,-1,-1).
```

This is valid only when the optical particle, including facet visibility and
material assignment, has the asserted reflection plane and the selected PO
tracer is numerically invariant under that reflection. The program cannot
prove this property from a particle file. Validate every new particle class
and parameter regime against one full-gamma run. `N` remains the number of
actually traced beta/gamma orientations. Use an even full count with the audit
modifier and exactly half that count with mirror; for example, compare
`--so3-quaternion 4096 --so3-mirror-audit` with `--so3-quaternion 2048
--mirror-gamma`. These runs share the same base points, so their difference
measures numerical mirror consistency instead of two-sample Hammersley noise.
Also validate the normal full-domain sequence against an independent dense
result. Check backscatter separately because a small global L2 error can hide
a local pole discrepancy.

The remaining laboratory angle alpha is not retraced. A rotation around the
incident beam is equivalent to changing scattering azimuth phi, so each theta
row is accumulated as

```text
M_avg(theta) = (1/Nphi) sum_phi M(theta,phi) L(-phi).
```

Here `L` is the Stokes reference-plane rotation; its Q/U block contains
`cos(2 phi)` and `sin(2 phi)`. Multiplication is on the right because this
rotation changes the incident polarization basis. At theta=0 and theta=pi the
azimuthal basis is singular: the code averages without `L` and then applies the
exact forward/backward pole form. This is the same implementation used by the
regular variable-phi path.

The mode requires `Nphi >= 2`. Recommended production form:

```bash
mbs_po --method po ... --so3-quaternion 4096 \
    --scattering-diffraction-sampling 2 --latitude-phi-grid
```

Use `--so3-full-quaternion N` only to audit the reduced result. Its `N` counts
full three-dimensional rotations, whereas the reduced mode's `N` counts traced
beta/gamma particle orientations; its phi grid performs the alpha quadrature.

### Parallel tracing of orientation files

`--parallel-trace` accelerates CPU PO calculations with `--orientation-file`.
It gives each OpenMP worker its own particle, scattering state, and beam buffers.
`--threads N` controls both tracing and diffraction workers. Without this flag,
tracing remains serial; diffraction keeps its existing parallel implementation.
With one thread the original serial tracing path is used.

The file still contains one `beta_deg gamma_deg` pair per line, in degrees;
comments beginning with `#` are allowed. Each row keeps its original equal
weight. Coherent Jones sums remain inside each orientation, followed by the
orientation average of Mueller matrices. For example:

```bash
cat > orientations.txt <<'EOF'
# beta_deg gamma_deg
0 0
60 0
90 180
120 90
EOF
cpu/bin/mbs_po_mpi --method po --backend cpu \
  --particle 1 10 10 --refractive-index 1.31 0 --wavelength-um 0.532 \
  --orientation-file orientations.txt --parallel-trace --threads 4 \
  --scattering-grid 170 180 4 40 --max-reflections 6 \
  --cutoff-profile off --output results/file_average --close
```

Use one MPI rank: orientation-file runs do not partition work between ranks.
This option requires CPU PO and an orientation file; it is rejected for fixed
orientations, GO, and CUDA. Worker-local tracing buffers increase peak RAM.
Checkpoint/resume uses the same orientation order and weights, so serial and
parallel tracing can continue the same checkpoint.

### Reusing exact duplicate orientations

Add `--deduplicate-orientations` to trace each exactly equal beta/gamma pair
once. Equality is checked on the numeric angles after reading the file;
nearby angles, symmetry-related nodes, and different gamma values at a pole
are not merged. If a pair occurs `c` times in an original file of `N` rows,
its Mueller weight becomes `c/N`. The intensity average therefore keeps the
original rule, including intentional repeated rows used to encode weights.
This flag does not reduce the number of different sampled orientations.

The flags can be used independently or together. For example, add a second
`60 0` row to the file above and run:

```bash
cpu/bin/mbs_po_mpi --method po --backend cpu \
  --particle 1 10 10 --refractive-index 1.31 0 --wavelength-um 0.532 \
  --orientation-file orientations.txt --parallel-trace \
  --deduplicate-orientations --threads 4 \
  --scattering-grid 170 180 4 40 --max-reflections 6 \
  --cutoff-profile off --output results/file_average --close
```

Five input rows then require four traces, with weights `1/5,2/5,1/5,1/5`.
The log reports input rows and unique traces. Both flags are opt-in and require
CPU PO with `--orientation-file`, in a single MPI process. Deduplicated
checkpoints include the multiplicities/weights in their signature: resume
with the same file and deduplication option. A checkpoint for a different
weight distribution is not reused. Runtime comparisons of the same finite
24-row rule on three dust particles gave about 5x combined speedup; this is
workload dependent and worker buffers increase RAM.

### Physical analytic averaging at exact backscatter

`--analytic-backscatter` uses a physical control for **M11 at 180 degrees**:

    mean = known mean(C) + sum_i weight_i * (full_MBS_M11(i) - C(i)).

C retains entry/exit transmission, two internal reflections in both orders,
angular Fresnel coefficients, total-internal-reflection phases and the coherent
cross term between the two entry faces. Right-angle shared edges, opposing
parallel faces and edge lengths are detected from the geometry. Rectangular
and regular hexagonal prisms each have 12 return strips. For a hexagonal base,
the rectangular strip approximates its aperture.

The finite sinc² edge profile and optical Fourier-Legendre/Bessel phase moments
are integrated analytically. Smooth physical amplitude coefficients require
one-dimensional numerical preparation, reused for identical strips. The mean
is checked at degrees 96/160, then 320 when needed, with a 1e-6 refinement limit.
This does not fit or integrate a probability density in place of scattering.

The solver still sums **all traced complex beams** before forming full M11.
Subtracting C from that full intensity retains longer paths, finite-window
corrections and cross-family interference in the residual. An approximate
control does not replace the full MBS model with the strip approximation.

```bash
cpu/bin/mbs_po_mpi --method po --backend cpu \
  --particle 1 101.02 101.02 --refractive-index 1.31 0 \
  --wavelength-um 0.532 --max-reflections 20 \
  --sobol-seed 4096 42 --analytic-backscatter --threads 4 \
  --scattering-grid 179 180 4 4 --cutoff-profile off \
  --output results/analytic_backscatter --close
```

Use `--analytic-return-order K` (1–8, default 1) to add longer return-image
self terms with `p+q <= K+1` for each entry face: p counts longitudinal round
trips, and `2q-1` counts lateral reflections. For example, append
`--analytic-return-order 3` to the preceding command; reflection depth must
satisfy `--max-reflections >= 2*K+1`. Each self term cancels its own optical
phase; its edge integral is analytic and its Fresnel amplitude is prepared
by one-dimensional quadrature. Cross-family terms remain in the full numerical
residual. Orders 3–8 barely changed scatter for the tested 1:1 prism at n=1.31,
so order 1 remains the default.

Requires single-rank PO CPU/CUDA, real nonabsorbing index > 1, coherent accumulation,
a convex particle with suitable edges and an exact 180-degree row. Supported
rules: Sobol, seeded Sobol, Hammersley, lattice and Euler quadrature. A reduced
beta/gamma domain is accepted only after verifying symmetry of C; use
`--symmetry 1 1` if that check fails. Multi-size, adaptive grid/depth searches
and mirror-gamma are currently rejected.

Only M11 of the 180-degree row changes in the ordinary `.dat`. Other elements
and directions retain their ordinary numerical estimates. The same correction
applies to no-shadow output. `<name>_analytic_backscatter.tsv` records raw and
hybrid means, known/sampled control means, residual and moment convergence.
`<name>_analytic_backscatter_samples.tsv` records each orientation and weight.
A poorly sampled estimate can be negative; it is not clipped, to avoid bias.

At fixed N the number of traces is unchanged. Any practical acceleration must
come from a lower N at the same full-mean error; it is geometry and size
dependent and is not guaranteed. Compare independent Owen scrambles rather
than interpreting one run as an error certificate. Use
`scripts/benchmark_analytic_backscatter.py` to compare raw/hybrid scatter on the
same orientations.

### Analytic physical components at every scattering angle

`--analytic-facet-average` corrects **M11 on every theta row** using reflected
facet self terms and projected shadow apertures. All native complex beams are
summed before forming the full numerical residual; internal paths, clipping
and all cross terms remain. Other Mueller elements retain numerical estimates.
The trace count at fixed N is unchanged.

Facet incidence differs from scattering angle: mu=n·u for the unit outward
normal n, while theta=acos(-u·v). The source direction u points **toward the
source**, and v toward the observer; theta=0 is forward. The control retains
the Fresnel dependence on each mu, including oblique incidence. Simultaneously
rotating geometry, source and observer preserves M11. `Control::Evaluate(u,v)`
normalizes directions and derives the angle from their pair; `SourceFrame`
and `Observer` construct an arbitrary incidence axis and azimuth reference for
CPU/CUDA. Tangency within 8 FP64 epsilons has the same boundary on both.
The CLI samples facet incidence through particle rotations, so no extra flag
is required. A full Haar mean is independent of the laboratory illumination
axis; this invariance does not apply to an aligned ensemble.

`--haar-alpha` adds an independent third Owen-Sobol coordinate for laboratory
alpha. The old beta/gamma points are preserved. Nphi=1 is sufficient for the
orientation measure; more scattering azimuths provide additional averaging.
Alternatively use `--so3-full-quaternion N`. Two-angle Sobol without alpha is
rejected for this component.

```bash
cpu/bin/mbs_po_mpi --method po --backend cpu \
  --particle 1 30.3063 30.3063 --refractive-index 1.31 0 \
  --wavelength-um 0.532 --max-reflections 20 \
  --sobol-seed 4096 42 --haar-alpha --analytic-facet-average \
  --threads 4 --scattering-grid 0 180 1 36 \
  --cutoff-profile off --output results/analytic_all_angles --close
```

The reflection phase vector is k(u+v), with length 2k sin(theta/2). The shadow
projection vector is k[v-(u.v)u], with length k sin(theta). Angular Fresnel is
retained. The Legendre addition theorem and Rayleigh expansion analytically
integrate spin and oscillatory orientation phases, sharing the same R(mu)
moments across the theta grid. Smooth 1D Fresnel preparation, radial Green
tabulation and polygon-edge quadrature remain numerical. Reflection changes
are checked to1e-4; a small shadow change uses the combined-control scale.
Up to320 harmonics and768 edge nodes are used. Setup time can be substantial
for large particles and is reported separately.

Congruent facets share a self-mean boundary integral; physical normals remain
distinct in point controls and the coherent projected-area mean. Two radial
tables permit64 million FP64 entries each, about1GiB combined, accommodating
the891.3um prism on0–25° grids. Chunked frames and omission of unused2D Haar
samples save approximately88N bytes per process, apart from the current chunk.

At0° the reflected component vanishes. The coherent projected-area square
has a closed spherical mean using all pairs of facet normals; it matches
forward shadow self intensity for convex particles. Nonconvex shadow/clipping
differences remain in the full residual. Vacuum n=1+0i receives no correction.
Absorbing indices with Re(n)>=1 are supported. The control and native external
reflection use complex Fresnel coefficients. Entry transmission uses the same
complex normal wavevector, so reflection and transmission satisfy the interface
boundary conditions in the complex Snell basis. Subsequent internal propagation
and splitting retain the real-ray approximation.
At exactly n=1+0i, CPU and resident CUDA tracing transmit the incident direction
and Jones matrix unchanged and produce zero reflection, including grazing rays.
Normal incidence is detected from the cross product of the direction and normal.
Small nonzero tangential components survive even when the cosine rounds to one,
preserving Snell refraction and interface phase matching. CPU and resident CUDA
tracing use the same criterion.

For absorbing beams, the default one-point attenuation and the interface phase
anchor use the aperture's area centroid, which is independent of collinear edge
subdivisions. Optical-path gradients use a noncollinear triangle even when the
first three vertices lie on one edge. Apertures outside the fixed edge buffer
retain the prepared surface sign, attenuation and phase; their full geometry is
scaled in size sweeps. They also contribute to forward extinction and angular
control points. CUDA evaluates the entire affected orientation on CPU, preserving
coherent cross terms, including in shared size sweeps. Ordinary small-aperture
diffraction continues to use the existing fast kernels.

PO defaults to the previous projected shadow aperture:
`--po-shadow-model projected`. Replacing it with a surface term worsened the
ka=40 column comparison against BEM, so the surface model is now explicit.
This is a partial model rollback, not a repair of the remaining MBS error.
The projected model retains its known nonzero scattering residual at n=1.

`--po-shadow-model surface` selects the coherent incident-field term on the
actual illuminated facets, including tangent facets and visible clipped patches
for nonconvex geometry. It restores the n=1 null without forcibly zeroing the
result, but does not guarantee better finite-contrast accuracy. It cannot be
combined with `--incoherent`.

Both models retain the aperture-centre phase corrections on CPU, CUDA and
shared size paths, and surface-current signs based on polygon winding relative
to the facet normal. The model is included in checkpoint and FullAuto identities
so unlike results cannot be reused together. The `--analytic-shadow-control`
option selects a variance-reduction control and does not replace `--po-shadow-model`.

`--analytic-shadow-control facets|circular|off` selects the shadow model.
Default `facets` uses projected-facet self terms and coherent area at0°.
`circular` uses a circular diffraction aperture with geometry-derived mean
projection radius and the original orientation-dependent area; its mean is
analytic. The approximation is corrected in the residual. `off` retains only
reflection. No-shadow runs exclude shadow corrections; no-shadow output
receives reflection correction alone.

`<name>_analytic_facets.tsv` records raw/hybrid means, known/sampled controls,
residual, refinement and setup. `--analytic-facet-samples` writes optional
per-orientation/per-angle diagnostics. Combining `--analytic-backscatter`
adds its return correction at180°; `<name>_analytic_combined.tsv` reports the
composed output. Individual control summaries retain their own raw-MBS estimator.

Requires single-rank coherent PO CPU/CUDA, one size, fixed grids/depth and full Haar
sampling. Arbitrary faceted shapes are supported; use `--symmetry 1 1` when
control symmetry is not verified. The three-prism8x512 comparison gave variance
ratios about0.77–1.52; some angles worsened. This is not a measured runtime-to-
tolerance speedup or an analytic closure of all internal paths/interference.

### CUDA analytic components and physical-mean cache

`scripts/run_gpu_multilevel.py` combines a large inexpensive coarse sample
with a smaller coupled fine-minus-coarse sample:
M_fine=mean_Nc(M_coarse)+mean_Nf(M_fine-M_coarse).
These are Mueller intensities from complete coherent fields at each pose.
Eight final scramble estimates retain the covariance of their components.
Defaults use depth8/cutoff0.001 and depth12/cutoffoff. Confidence and successive
refinement changes must be below3% at every row, with all Mueller elements
scaled by M11 to handle zeros.

```bash
python3 scripts/run_gpu_multilevel.py \
  --binary gpu/bin/mbs_po_gpu_double --case test2 --output results/test2 \
  --gpus 0 1 2 3 --threads 16 --phi-points 4
```

The test1/test2 presets are446.7×138.9um and891.3×207.8um, index1.3116,
wavelength0.532um, theta0–25° with267/531rows. Physical values and theta files
can be overridden. `--cuda-lib-dir PATH` optionally configures CUDA libraries;
`--dry-run` prints the configuration. `status.json` records progress and
`mueller_multilevel.dat` the result, retaining all raw GPU runs. Completed
jobs are reused only with matching binary and physical inputs. A controller
lock protects each output directory; after a crash check `.job.json` PIDs
before resuming, to avoid duplicating a still-live GPU process.

Experimental `--analytic-azimuth-gaussian` supplements `--analytic-facet-average`
with a circular Gaussian aperture control for each retained internal beam.
Its projected area A and actual Jones norm set peak=||J||² A²/(2 lambda²)
and kappa=2 pi A/lambda². Primary reflections and shadow retain their separate
controls. For beam polar angle theta_b, the exact conditional alpha mean is
peak exp[-2 kappa sin²((theta-theta_b)/2)] I0e(kappa sin(theta) sin(theta_b)),
where I0e(x)=exp(-x) I0(x); see
[NIST DLMF 10.32.1](https://dlmf.nist.gov/10.32.E1).
The native coherent field receives E_alpha C-C; the Gaussian approximation
changes only the control, while polygon diffraction and all interference stay
in the residual. An alpha-independent polar exponent window at64 applies to
both terms and preserves the conditional identity. Vacuum gets no control;
the azimuth correction vanishes at both poles. `_analytic_azimuth.tsv` reports
components, the result and overhead; `--analytic-facet-samples` additionally
records orientation values. Variance can increase at some angles, so compare
independent seeds before enabling this option for production.

Haar alpha, analytic facets and analytic backscatter now support CUDA in their
supported orientation modes. Physical means are prepared on the host; a
separate FP64 CUDA kernel evaluates orientation-dependent apertures. Full
coherent diffraction retains the existing optimized CUDA batch/multi-device
backend. CUDA failures do not silently substitute CPU full-field calculation.

`--analytic-mean-cache FILE` reuses verified means only for identical geometry,
index, wavelength, theta grid, shadow model and algorithm revision. The full
input hash is checked, writes are atomic and process locks prevent concurrent
preparation by four GPU jobs. The parent directory must exist. This cache
saves setup work, not orientation samples or residual accuracy checks.

`--analytic-mean-threads N` sets a separate, positive CPU thread count for
analytic mean preparation. It does not change the tracing thread count.
Fullauto honors this explicit value first, then an explicit `--threads N`.
Otherwise it reserves the selected GPUs' share of physical CPU cores, capped
at 32 (CPU mode divides cores between CPU workers). Effective parallelism is
also limited by the number of theta rows. Cache lock waits, missing rows and
refinement pass timings are logged. Without fullauto or an explicit value,
the existing OpenMP thread setting is retained. This option requires analytic
controls; it is rejected with GO, incoherent fullauto, or controls disabled.

Fullauto verifies a rotational symmetry with both a geometric facet bijection
and paired numerical equality checks. The latter bounds all 16 Mueller
components and their ratios by M11 on eight paired seed blocks. It does not
require the individual low-sample pilot means to have bounded Fieller
intervals: those intervals can be broad even for numerically identical
rotations. Production confidence intervals, cutoff validation and independent
final audits retain their existing criteria. See
[FULLAUTO_SYMMETRY_SETUP_RU.html](FULLAUTO_SYMMETRY_SETUP_RU.html) for the bound,
real prism validation and measured setup timings.

Use independent seeds with CUDA_VISIBLE_DEVICES=0,1,2,3 in separate processes,
with distinct output paths and the same mean-cache path. The new Haar alpha
makes Nphi=1 a valid orientation measure; larger phi grids need separate speed
and error validation. Optional per-orientation samples currently require
single-orientation GPU batches and should be disabled for production. The
current return-control diagnostic path has the same limitation. Select FP32
or fast math only after pointwise validation; V100 also has fast FP64.

### Pilot calibration and multi-level GPU optimization

`benchmark_gpu_optimized.py` validates warp/thread CUDA kernels, blocks64/128/256
and CPU/GPU overlap on identical orientations, then ranks phi4/8/16 by stage
time times worst normalized confidence interval squared. This is a pilot
forecast; final accuracy still requires production measurements.

Reflection/shadow coefficients are fitted on8 training scrambles and selected
against fixed unit weights on8 different validation scrambles. A held-out M11
variance reduction greater than30% is required. Coefficients are frozen before
production and bounded to[-4,4]; production seeds must be disjoint. The estimator
is `mean(Y-b_ref*C_ref-b_shadow*C_shadow)+b_ref*E(C_ref)+b_shadow*E(C_shadow)`.
The other15 Mueller elements retain their complete-field estimates.

```bash
python3 scripts/benchmark_gpu_optimized.py \
  --binary gpu/bin/mbs_po_gpu_double --case test1 --output calibration/test1 \
  --gpus 0 1 2 3 --threads 16 --pilot-count 32768
python3 scripts/run_gpu_optimized.py \
  --binary gpu/bin/mbs_po_gpu_double --case test1 --output results/optimized_test1 \
  --calibration calibration/test1/calibration.json \
  --depths 8 10 12 --level-cutoffs .001 off off \
  --initial-counts 131072 8192 8192 --gpus 0 1 2 3 --threads 16
```


`--case test3` selects the316.2×123.8 µm column and227 angles from170° to180°.
Use `--theta-grid-file` to preserve a supplied reference grid. `--gpus` accepts
any number of distinct devices. Calibration also accepts size, index and
wavelength overrides; `--fine-depth 18` sets its kernel-test depth.
`--analytic-controls off` keeps the complete coherent estimator when analytic
mean tables exceed their memory budget. Repeated depths require a strictly
smaller cutoff. A backward campaign can use:

```bash
--depths 8 12 18 18 --level-cutoffs .001 .001 .001 off \
--initial-counts 131072 8192 8192 1024 --min-correction-count 1024
```

The last paired level adds weak beams at the same depth18. Its final target
is18/off. All16 entries are combined per seed before estimating intervals;
analytic coefficients are unused when controls are disabled.

`--calibrate` in the second script runs calibration first. Calibration requires
an identical binary and physical/grid hashes. `--theta-grid-file`, `--mean-cache`
and `--cuda-lib-dir` select existing inputs and runtime libraries.

Three levels estimate `mean(M8)+mean(M10-M8)+mean(M12-M10)` using paired poses
within each difference. Cost/variance allocation forecasts sample budgets; the
classical1/N variance law is not assumed to prove Owen-QMC accuracy. Final
per-seed combination retains covariance. Stopping requires an independent check
of a larger coarse count with the current corrections held fixed, two successive
full-estimator changes below tolerance, and all16 pointwise95 intervals scaled
by M11 below tolerance. Once coarse refinement is verified, refine the dominant
physical correction. `--allocation double` doubles every level instead.
`--max-growth 2|4|8` caps budget growth per round(default4). An already precise
estimate can be checked against its nearest nested N/2 predecessor, with current
physical corrections held fixed, instead of a very sparse warmup.
`--max-count`/`--max-rounds` bound work; exhaustion yields
`requires_further_sampling`, not convergence. Retain `jobs/`, `status.json`,
`per_angle_accuracy.csv` and `mueller_multilevel.dat`. Serialize benchmark series
on shared GPUs/CPUs to avoid competing measurements.

Solver options:

- `--analytic-control-weights FILE`: theta_deg/reflection_weight/shadow_weight
  TSV; every theta must match; finite coefficients in[-4,4], fitted independently.
- `--orientation-pipeline`: persistent CPU producer overlaps CUDA diffraction
  with the next prepared chunk. Two chunks share the host memory budget; OpenMP
  thread count is explicit in the background thread. Fixed weighted CUDA PO only,
  without per-orientation diagnostics.
- `--profile-phases`: emits `_phase_timings.tsv`; overlapped stage sums may
  exceed wall time. Summed CPU-thread wall time is explicitly distinguished.

Analytic CUDA scratch buffers and geometry/theta data are retained per
thread/device. Kernel calibration uses the existing `MBS_GPU_BLOCK` and
`MBS_GPU_WARP_BEAMS` settings, recorded in job configuration.

## Scattering grids

| Flag | Arguments | Description |
|---|---:|---|
| `--grid` | `T1 T2 Nphi Nth` | Uniform theta grid from `T1` to `T2` degrees. Output has `Nth + 1` theta rows. |
| `--grid` | `R Nphi Nth` | Backscatter cone grid of radius `R` degrees. |
| `--tgrid` | `FILE` | Non-uniform theta grid in degrees, one row per theta value. |
| `--auto_tgrid` | `EPS` | Adaptive theta grid by bisection. |
| `--auto_phi` | none | Choose `Nphi` automatically from size parameter. |
| `--nphi` | `N` | Override phi count. Highest priority for phi. |
| `--diffraction-limit-grid` | `FACTOR` | Derive uniform theta and equatorial-phi steps from the diffraction estimate. |
| `--latitude-phi-grid` | none | Reduce the phi count in proportion to `sin(theta)` away from the equator. |
| `--filter` | `DEG` | Restrict output to a backscattering cone. Legacy/debug use. |
| `--point` | none | Backscatter point mode. Legacy; avoid for optimized regular-grid production. |

Priority:

| Quantity | Priority |
|---|---|
| Theta grid | `--tgrid` > `--grid` > `--auto_tgrid` > `--auto` > default |
| Phi grid | `--nphi` > `--grid` > `--auto_phi` > `--auto` > default |

For full angular integrals use `--grid 0 180 Nphi Nth`. Endpoint rows are physical half-cells; they must not have zero weight.

### Diffraction-limit and latitude-phi grids

For a PO `--diffraction-grid DIV` run, `--diffraction-limit-grid FACTOR`
derives the scattering grid from the longest edge of any current particle
facet, `lmax`, and wavelength `lambda`. This is not the particle diameter or
the maximum distance between arbitrary vertices:

```text
xi = FACTOR * 0.69 * lambda / lmax
Ntheta = ceil(pi / xi)
Nphi,eq = round_up_6(max(12, ceil(2*pi / xi)))
```

`xi` is in radians and the output contains `Ntheta + 1` theta rows from zero
to pi. `FACTOR=1` uses the diffraction-width estimate literally;
`FACTOR=0.5` approximately halves both angular steps, while a factor above
one makes the grid coarser. This is an a-priori resolution estimate, not an
a-posteriori accuracy guarantee. Validate a production factor against a finer
one for every required Mueller element.

With `--latitude-phi-grid`, each theta row uses

```text
Nphi(theta) = min(Nphi,eq,
                  round_up_6(max(12, ceil(2*pi*sin(theta) / xi))))
```

The equatorial spacing is unchanged, while redundant azimuth samples are
removed near the poles. Counts are rounded to a multiple of six, and a pole
shares its neighboring work group for stable basis handling. Results are
still accumulated into the full rectangular `Nphi,eq` output layout, so the
file format does not change.

The variable latitude grid supports `--method po --diffraction-grid DIV` and
the symmetry-reduced `--so3-quaternion N` path, one particle size per process.
For SO(3), prefer `--scattering-diffraction-sampling Q`; the unified
`--diffraction-sampling Q` is itself a primary regular orientation rule.
`--diffraction-limit-grid` conflicts with explicit
`--nphi`; the latitude grid is not supported by a shared serial multi-size
trace. Run each size in its own process so `lmax` and the grid are recomputed.

```bash
CUDA_VISIBLE_DEVICES=0,1,2,3 \
MBS_GPU_GROUPS=1 MBS_GPU_MULTI_MAX=4 \
gpu/bin/mbs_po_gpu_double --po -p 1 100 70 --ri 1.3116 0 -w 0.532 \
    -n 8 --diffraction-grid 2 --diffraction-limit-grid 0.5 \
    --latitude-phi-grid --threads 32 --close -o results/column
```

## GPU and multi-GPU

### CUDA backend

| Flag | Description |
|---|---|
| `--gpu` | Use CUDA diffraction backend. Optional in `gpu/` binaries because they default to GPU. |
| `--cpu` | Force CPU backend from a GPU-capable binary. |
| `--fft` | Use cuFFT angular phi interpolation backend. Requires GPU. |
| `--threads N` | OpenMP host worker threads. Also controls tracing-side parallelism before GPU diffraction. |

For fixed-orientation CPU PO, the direction-grid calculation is parallelized
over azimuth rows when the grid is large enough to amortize OpenMP startup.
Each worker owns disjoint Jones/Mueller cells, while beam contributions to a
cell are still accumulated in their original order. Results are therefore
independent of `--threads` up to ordinary floating-point output precision.

For regular polygon phases the CPU PO loop evaluates four adjacent theta
directions together with AVX2. The implementation preserves the edge
accumulation order in every lane. A small phase or an active near-singular
denominator selects the original stable scalar formula for that group. The
selection is automatic, introduces no tolerance visible to the command line,
and is active in the standard CPU build. The temporary phase and sine/cosine
arrays use a vertex-major, theta-contiguous layout. Consequently, each AVX2
edge update loads four adjacent theta values directly instead of gathering
them from four rows. In the representative absorbing concave benchmark this
layout changed the median time from 12.76 s to 11.37 s (1.12x) relative to the
preceding vectorized implementation, while the written Mueller table remained
bit-identical.

GPU runtime errors are fatal in the split GPU build. For debugging only:

```bash
MBS_GPU_ALLOW_FALLBACK=1 gpu/bin/mbs_po_gpu_float_fast ...
```

### Why the GPU version is faster

The expensive PO part is the repeated evaluation of the same beam aperture integral for many detector directions and many orientations. The CPU traces rays and prepares compact beam records; the GPU then evaluates diffraction and, in the fast paths, Mueller accumulation on a large regular grid.

| Work item | CPU path | GPU path | Parallel granularity |
|---|---|---|---|
| Ray tracing through facets | OpenMP over orientations/gamma blocks | `--gpu-trace-prefilter` moves facet ordering and projected candidate filtering to CUDA; exact intersections and beam splitting remain CPU-side | Orientation/chunk level |
| Beam packing | CPU host code | CPU prepares `GpuBeam`/packed beam buffers and copies to device | Beam records |
| Edge diffraction | Scalar/vector CPU loops | CUDA kernels in `GpuDiffraction.cu` | Beam x theta x phi x orientation |
| Jones coherent sum | CPU arrays of complex 2x2 matrices | Atomic or no-atomic device kernels | Grid cell and orientation |
| Jones to Mueller | CPU after Jones sum | Separate `mueller_batch_kernel` or fused in diffraction kernel | Grid cell |
| Multi-`k_eq` scans | Repeat diffraction per size | Optional fused multi-`k_eq` CUDA pass | Size x beam x grid |
| FFT phi interpolation | CPU direct phi grid unless disabled | cuFFT low-phi pass plus zero-padding reconstruction | Theta/orientation batches |

The main speedup comes from exposing a very large product of independent operations:

```text
Nwork ~= Norient * Nbeams_per_orientation * Ntheta * Nphi
```

Each beam/direction contribution is mostly independent until the coherent Jones sum. That makes the diffraction stage a good CUDA workload: many threads do the same edge-integral arithmetic over different `(orientation, beam, theta, phi)` combinations.

### Atomic and no-atomic GPU accumulation

There are two families of CUDA accumulation paths in `src/cuda/GpuDiffraction.cu`.

| Mode | Main kernels | How accumulation works | When useful |
|---|---|---|---|
| Atomic Jones accumulation | `diffraction_kernel` | Each thread computes one beam/grid contribution and uses `atomicAdd` into the complex Jones buffer. Afterwards `mueller_batch_kernel` converts the summed Jones matrix to Mueller. | General fallback, supports more combinations such as no-shadow output. |
| No-atomic grid kernels | `diffraction_grid_kernel` | Work is reorganized so a thread owns a grid/output slot and loops over beams, avoiding multiple writers to the same Jones cell. | Full-only output when memory/layout allows it. |
| Fused Mueller kernels | `diffraction_grid_mueller_kernel`, `diffraction_grid_mueller_full_kernel`, `*_full8_kernel`, `*_mixed8_kernel` | The kernel computes coherent Jones locally for an output slot and immediately converts/adds Mueller, avoiding large intermediate Jones buffers. | Fast production path for full-only GPU runs. |
| Staged orientation Mueller | `diffraction_grid_mueller_orient_kernel` + `reduce_mueller_orient_kernel` | First writes per-orientation Mueller, then reduces orientations. | Reduces contention and gives a deterministic reduction shape for large orientation batches. |
| Multi-`k_eq` fused | `diffraction_grid_mueller_multik_kernel` | Computes several nearby equivalent sizes from one packed beam batch. | Shared-batch `--multikeq` scans. |

In the atomic path the atomics are on the real and imaginary components of the 2x2 Jones matrix:

```text
J00.re, J00.im, J01.re, J01.im,
J10.re, J10.im, J11.re, J11.im
```

For `_noshadow` output the same set of atomics is also applied to the no-shadow Jones buffer. This is correct for coherent PO because beams must be summed as Jones amplitudes before conversion to Mueller. The cost is contention when many beams hit the same detector cell.

The no-atomic/fused paths avoid that contention by changing ownership: one CUDA thread or thread group owns an output grid element and accumulates the beams for that element in registers/local variables. This is often faster for full Mueller output because it reduces global-memory atomics and may skip the large intermediate Jones buffer. The tradeoff is that these paths are more specialized and may be disabled for diagnostic modes that require extra outputs.

Useful controls:

| Environment variable | Effect |
|---|---|
| `MBS_GPU_NO_ATOMICS=1` | Force no-atomic path when supported. |
| `MBS_GPU_NO_ATOMICS=0` | Force atomic path for comparison/debugging. |
| `MBS_GPU_FUSED_MUELLER=1` | Prefer fused diffraction-to-Mueller kernels when no-atomic mode is active. |
| `MBS_GPU_STAGE_MUELLER=1` | Use staged per-orientation Mueller plus reduction where supported. |
| `MBS_GPU_NO_VERTEX_CACHE=1` | Disable cached/packed vertex path for debugging. |
| `MBS_GPU_COMPACT_BEAMS=0` | Disable compact packing for beams with at most 8 vertices and use the general layout for diagnostics. |
| `MBS_GPU_COMPACT_BEAM4_SPLIT=0` | Disable the automatic separate four-vertex layout for triangles/quadrilaterals and use the previous eight-vertex compact layout. |
| `MBS_GPU_WARP_BEAMS=0/1` | Override automatic beam reduction: one thread per output (`0`) or one warp per output (`1`). Coherent runs use the GPU FP32:FP64 ratio; incoherent runs use a warp for at least 32 beams per orientation and at most 200,000 orientation-grid output cells. |
| `MBS_GPU_WARP_GRID_3D=0` | Disable the 3D-grid specialization when warp reduction is active. |
| `MBS_GPU_THREAD_GRID_3D=0/1` | Override the tiled 3D-grid layout for the consumer thread path. Automatic mode uses it with a 64-thread block when edge padding is at most 15%. |
| `MBS_GPU_TIMING=1` | Print GPU timing breakdown for count/pack/copy/kernels/d2h/add. |
| `MBS_GPU_BLOCK=N` | Override CUDA block size: 64 (default), 128, or 256. |
| `MBS_ORIENTATION_TIMING=1` | Print summed CPU time for rotation, tracing, and prepared-beam construction. |

For coherent runs, the automatic reduction decision uses CUDA's reported
FP32:FP64 throughput ratio. A ratio of 16 or greater selects the compact
thread-per-output kernel. For incoherent runs, the workload shape controls the
choice: at least 32 beams per orientation and at most 200,000
orientation-grid output cells select warp reduction; other cases select the
thread kernel. The incoherent kernel omits the common scalar beam phase
exactly, using `Mueller(c J) = |c|^2 Mueller(J)`, and evaluates only the local
aperture phase in the selected GPU storage precision. Coherent Jones summation
retains precise phase evaluation.
With the default 64-thread block, the thread path also uses a `16 theta x 4
phi` tiled CUDA grid when padding incomplete edge tiles adds no more than 15%
work. It removes two integer divisions from each output thread and changed
wall time by 0-11% in the validation set. `MBS_GPU_TIMING=1` reports both the
reduction and layout as `reduction=thread|warp` and `layout=3d|flat`.

For the compact thread path, automatic packing separates polygons with at most
four vertices from polygons with five to eight vertices. If a calculation also
contains larger polygons, they remain in the general 32-vertex layout; all
three layouts are consumed by one fused kernel. Triangles and quadrilaterals
use compile-time loop lengths when every compact polygon has at least three
vertices. Packing uses one stable bucket pass instead of scanning the beam list
once per vertex count. No option is required: this is the default GPU path.

On the RTX 3080 Ti concave absorbing probe, the compact split reduced summed
FP32 CUDA-kernel time by about 4% and complete GPU diffraction time by about
3%. On an aggregate containing 3--10-vertex output polygons, it reduced FP32
kernel time by 13% and complete GPU diffraction time by 14%; the corresponding
FP64 reductions were 4% and 6%. End-to-end gains are smaller when unchanged CPU
tracing dominates. The release gate compares both the all-compact and mixed
paths with `MBS_GPU_COMPACT_BEAM4_SPLIT=0` in both precision profiles.

The diagnostic target below compares FP64 direct quaternion-vector rotation
with a precomputed 3x3 matrix on the GPU:

```bash
make USE_CUDA=1 gpu_quaternion_probe
CUDA_VISIBLE_DEVICES=0 ./bin/gpu_quaternion_rotation_probe 65536 64 50
```

This probe does not calculate scattering and does not replace profiling of a
complete run. Direct quaternions provide uniform full-SO(3) samples in the
audit mode; by themselves they do not accelerate CPU tracing or CUDA
diffraction. The production `--so3-quaternion` speedup comes from symmetry and
from replacing alpha retracing by the scattering-phi integral.

Do not confuse this with full GPU ray tracing. The production GPU backend is
primarily a diffraction and Mueller-accumulation accelerator. Its automatic
tracing profile also performs topological facet ordering and conservative
projected filtering on CUDA in batches; exact polygon intersections and beam
splitting remain CPU-side. Unsupported candidate counts and polygons use the
exact CPU path.

For seeded Haar orientations of a hollow column (type 10), the automatic
profile runs the short facet lists on CPU and leaves diffraction on CUDA.
The [paired depth option](FULLAUTO.md#depth-and-cutoff-differences) needs
the CPU stack to preserve both terminal cuts.

For ordinary CUDA PO the facet prefilter is enabled automatically. The
explicit `--gpu-trace-prefilter` flag requests the same mode, while
`--no-gpu-trace-prefilter` disables it for an A/B reference. The validated
automatic settings are full topological sorting, sort-result caching,
conservative skip flags for large lists, 64 threads in the large-list kernel,
and one nonblocking CUDA stream per OpenMP worker. Multiple workers are
supported. A total
budget of approximately 512 beams is divided among them: with `--threads 8`,
each worker submits at most 64 beams. This bound is important because each
concurrent CUDA grid reserves kernel-stack backing. Do not set a large
per-worker batch merely because free VRAM appears available: eight batches of
2048 beams can exhaust a 12 GiB consumer GPU. If the initial batch still
exhausts CUDA stack backing, it is split recursively and the reduced limit is
remembered process-wide for all later batches and orientations.

If `--trace-limit-retries` is enabled, the largest successful enlarged beam
limit is also shared by all worker copies. Later orientations start at that
already allowed retry level instead of repeating a known-insufficient pass. The code
still counts the consumed retry levels from the original `--trace-max-beams`,
so it never raises the configured retry ceiling. On a 32-orientation
non-convex test this reduced median wall time from 11.12 to 8.00 s and reduced
full retry attempts from 30 to 7. Per-worker nonblocking streams reduced a
256-orientation run from 61.39 to 42.26 s; output tables and integral files
were byte-identical in both A/B checks.

Independent processes using the same physical GPU serialize only their heavy
trace-batch region through a PCI-addressed file lock. OpenMP workers within one
process retain their separate streams and overlap while sharing a default
512-beam in-flight budget. The per-process budget prevents per-worker batches
from multiplying CUDA workspace and kernel-stack demand without bound. After a
CUDA OOM both the batch size and the in-flight budget are halved. The file lock
still prevents independent programs from overlapping their heavy trace region.
Neither mechanism serializes diffraction kernels.

Expert overrides require `--allow-experimental-environment`:

| Variable | Default | Effect |
|---|---:|---|
| `MBS_GPU_TRACE_OPENMP=0/1` | `1` | Disable or enable GPU tracing from multiple OpenMP workers. |
| `MBS_GPU_TRACE_BATCH_BEAMS=N` | initial `ceil(512/threads)`, minimum 64 | Per-worker beam batch; reduced automatically after OOM, use an override only for measured tuning. |
| `MBS_GPU_TRACE_INFLIGHT_BEAMS=N` | `512` | Maximum combined trace-beam count across all OpenMP workers; reduced automatically after OOM. |
| `MBS_GPU_TRACE_FULL_SORT=0/1` | `1` | Disable or enable exact CUDA topological facet ordering. |
| `MBS_GPU_TRACE_SORT_CACHE=0/1` | `1` | Reuse exact ordering for identical direction/candidate keys. |
| `MBS_GPU_TRACE_LARGE_SKIP_FLAGS=0/1` | `1` | Emit conservative projected skip flags for lists of 25--256 facets. |
| `MBS_GPU_TRACE_LARGE_THREADS=N` | `64` | Large-list block size: 64, 128, or 256. |
| `MBS_GPU_TRACE_CACHE_FACETS=0/1` | `1` | Retain packed facet geometry in the per-worker CUDA workspace. |
| `MBS_GPU_TRACE_MIN_CANDIDATES=N` | `1024` | Minimum total candidate count before submitting a GPU batch. |
| `MBS_GPU_TRACE_NONBLOCKING_STREAM=0/1` | `1` | Use a separate nonblocking stream per worker; set `0` only for serialization diagnostics. |
| `MBS_GPU_TRACE_PROCESS_LOCK=0/1` | `1` | Serialize heavy trace batches across independent processes on the same physical GPU; set `0` only for controlled diagnostics. |
| `MBS_GPU_TRACE_PREFILTER_FIRST=0/1` | `0` | Diagnostic projected prefilter before sorting. |
| `MBS_GPU_TRACE_MARGIN=X` | automatic | Override conservative projected-bound margin. |
| `MBS_GPU_TRACE_TIMING=1` | `0` | Print H2D, small-kernel, large-kernel, and D2H timings. |
| `MBS_GPU_TRACE_VERIFY_SORT=1` | `0` | Compare CUDA ordering with the exact CPU result. |

### Multi-size and multi-GPU scans

`MBS_GPU_GROUPS=1` enables the dedicated exact scheduler for a variable
latitude-phi grid. Independent theta-row work groups are assigned dynamically
to visible GPUs. Orientation tracing and prepared beams remain shared in host
memory, while each GPU owns one CUDA workspace. Packed beams, weights, and
offsets are uploaded once per orientation chunk per device and reused for the
subsequent theta groups handled by that worker.

Select devices with `CUDA_VISIBLE_DEVICES`. Limit workers with
`MBS_GPU_MULTI=N` or `MBS_GPU_MULTI_MAX=N`; `MBS_GPU_MULTI=0` leaves one GPU.
This scheduler requires direct CUDA diffraction. FFT interpolation and
theta-zone beam filtering retain the existing path. Speedup is not necessarily
linear because CPU tracing, packing, PCIe transfers, final reduction, and
theta-group load imbalance remain in the wall time.

| Flag | Arguments | Description |
|---|---:|---|
| `--multigrid` | `Dmin Dmax N` | Log-spaced scan in maximum particle dimension. |
| `--multikeq` | `Kmin Kmax N` | Log-spaced scan in equivalent size parameter. |
| `--multikeq_list` | `FILE` | Exact list of `k_eq` values, one per line. |
| `--multigrid_parallel` | `N` | Run scan points as child processes; `0` means auto from the GPU list or CPU core count. |
| `--multigrid_threads` | `N` | OpenMP threads per child process. |
| `--gpu_devices` | `LIST` | Comma-separated CUDA device list, for example `0,1,2,3,4`. |
| `--multikeq_shared_batches` | none | Batch nearby `k_eq` values per GPU child and reuse tracing from the largest value in the batch. |
| `--multikeq_batch_ratio` | `R` | Maximum `kmax/kmin` inside one shared batch; default `1.05`. |

The parallel scheduler is process-based. It removes the scan flag from the
parent command, creates one output subdirectory per size or batch under `-o`,
then launches children with either `--rs SIZE`, `--k_eq K`, or a generated
`--multikeq_list FILE`. Each child writes stdout/stderr to
`<output>/<label>.run.log`.

With `--gpu`, each child is assigned one CUDA device by setting
`CUDA_VISIBLE_DEVICES` and `MBS_GPU_SLOT`. If `--gpu_devices` is omitted, the
code uses the CUDA devices visible to the process. `--multigrid_parallel 0`
means "use as many jobs as useful": for GPU runs this normally becomes the
number of listed/visible devices; for CPU runs it is limited by available host
threads. Use explicit `--multigrid_parallel N` when the machine is shared.

Exact multi-GPU scan, one process per active GPU slot and one independently
traced size per child:

```bash
gpu/bin/mbs_po_gpu_float_fast --po --pf particle.dat \
    --multikeq_list keq.txt --ri 1.6 0.002 -w 1.064 -n 12 \
    --oldauto 2 --grid 0 180 600 180 --fft --close \
    --multigrid_parallel 0 --multigrid_threads 16 --gpu_devices 0,1,2,3,4 \
    -o scan_exact
```

Shared-batch `k_eq` scan:

```bash
gpu/bin/mbs_po_gpu_float_fast --po --pf particle.dat \
    --multikeq_list keq.txt --ri 1.6 0.002 -w 1.064 -n 12 \
    --oldauto 2 --grid 0 180 600 180 --fft --close \
    --multigrid_parallel 0 --multigrid_threads 16 --gpu_devices 0,1,2,3,4 \
    --multikeq_shared_batches --multikeq_batch_ratio 1.05 \
    -o scan_shared
```

`--multikeq_shared_batches` is only for `k_eq` scans. Values close enough by
`--multikeq_batch_ratio` are grouped into one child. The child traces the
largest `k_eq` in the batch and reuses that prepared beam set for smaller
values, so it is faster but not identical to independent oldauto grids. Use a
tighter ratio for validation, and use exact mode when every size must have its
own oldauto reference grid.

Supported FP64 coherent direct scans of 2–32 sizes use fused multi-`k_eq`
diffraction and a direction-independent phase cache automatically. Float keeps
its opt-in policy. `MBS_GPU_MULTI_K_FULL=0` selects the per-size reference;
`MBS_GPU_MULTI_K_PHASE_CACHE=0` disables only the cache. See
[the cache scope and regression](DIFFRACTION_OPT_20260907.md).

For large direct `theta x phi` grids, host RAM can dominate even when GPU memory
is mostly free. The oldauto log prints a line like:

```text
Oldauto/random memory: gamma chunk=... (GPU host-RAM guard, MemAvailable=... MB, VmRSS=... MB, grid-transient=... MB, budget=... MB)
```

If `grid-transient` is comparable to the budget, lowering `--chunk` alone cannot
fix memory use; reduce `Nphi/Nth`, use `--fft`, increase the host RAM budget, or
split the calculation into smaller independent grids.

For oldauto/random checkpoints, the no-shadow Mueller grid is stored only when
no-shadow output is requested. Normal full-output runs therefore avoid keeping
and checkpointing a second full `theta x phi x 4 x 4` matrix, which matters for
large direct grids.

Common scheduler controls:

| Variable | Meaning |
|---|---|
| `MBS_PARALLEL_MEM_FRACTION` | Fraction of current `MemAvailable` divided among GPU child processes; default `0.70`. |
| `MBS_HOST_MEM_BUDGET_MB` | Hard host-memory budget seen by a child. The scheduler sets it automatically unless already set. |
| `MBS_HOST_MEM_FRACTION` | Fraction of current available host RAM allowed for prepared-orientation chunks. |
| `MBS_HOST_MEM_RESERVE_MB` | Host RAM reserve kept free by oldauto/random chunking; default `4096`. |
| `MBS_OLDAUTO_GRID_MEM_SAFETY` | Safety multiplier for direct-grid transient arrays; default `1.25`. |
| `MBS_OLDAUTO_BYTES_PER_GAMMA_MB` | Per-gamma host-memory estimate for prepared beams; default is conservative. |
| `MBS_OLDAUTO_GAMMA_CHUNK` | Default oldauto gamma chunk before the host-memory guard clamps it. |
| `MBS_PARALLEL_SHARED_KEQ=1` | Environment equivalent of `--multikeq_shared_batches`. |
| `MBS_PARALLEL_KEQ_BATCH_RATIO=R` | Environment default for `--multikeq_batch_ratio`. |

## All flags

### Method, particle, and physical parameters

| Flag | Arguments | Description |
|---|---:|---|
| `--po` | none | Physical Optics mode. |
| `--go` | none | Geometrical Optics mode. |
| `-p` | `TYPE L D [extra]` | Built-in particle. |
| `--pf` | `FILE` | Particle from file. |
| `--rs` | `SIZE` | Resize file particle by Dmax. |
| `--k_eq` | `X` | Resize by equivalent size parameter. |
| `--ri` | `Re Im` | Refractive index. |
| `-w` | `LAMBDA` | Wavelength in micrometers. |
| `-n` | `N` | Maximum internal reflections/refractions. |
| `--abs` | none | Enable absorption accounting. Also enabled automatically for nonzero `Im(ri)`. |
| `--abs_points` | `N` or `all` | Absorption sampling: center point or all polygon vertices. |

### Orientation flags

| Flag | Arguments | Description |
|---|---:|---|
| `--fixed` | `BETA GAMMA` | Single orientation in degrees. |
| `--random` | `Nb Ng` | Regular beta/gamma grid. |
| `--sobol` | `N` | Sobol orientations. |
| `--so3_quat` | `N` | Symmetry-reduced SO(3); alpha is integrated by scattering phi. |
| `--so3_mirror_audit` | none | Explicit nested reflected pairs for validating `--mirror_gamma`; even `N` only. |
| `--so3_full_quat` | `N` | Direct full-SO(3) quaternion audit. |
| `--sobol_seed` | `N S` | Sobol with explicit Owen seed. |
| `--sobol_ring` | `Nb Ng` | Sobol beta with gamma rings. |
| `--hammersley` | `N` | Hammersley orientation set. |
| `--lattice` | `N` | Rank-1 lattice orientation set. |
| `--lattice_z` | `N Z` | Rank-1 lattice with explicit generator. |
| `--euler_quad` | `Nb Ng` | Gauss beta x periodic gamma quadrature. |
| `--euler_adapt` | `Nb NgMax` | Gauss beta with adaptive gamma count. |
| `--montecarlo` | `N` | Pseudo-random Monte Carlo orientations. |
| `--adaptive` | `EPS` | Adaptive orientation convergence. |
| `--auto` | `EPS` | Auto theta, phi, and orientation count. |
| `--autofull` | `EPS` | Auto `n`, theta, phi, and orientations. |
| `--oldautofull` | `EPS` | Autofull search with oldauto final grid. |
| `--owen_avg` | `K` | Average final Owen seeds. |
| `--owen_seeds` | `S...` | Explicit final Owen seeds. |
| `--oldauto` | `DIV` | Physics-based regular grid. |
| `--ring_points` | `N` | Points per diffraction ring estimate. |
| `--mirror_gamma` | none | Use mirrored half gamma domain. |
| `--orientfile` | `FILE` | Load beta/gamma orientations in degrees from file. |
| `--parallel-trace` | none | Trace CPU PO orientation-file rows in parallel; worker count is `--threads`. |
| `--deduplicate-orientations` | none | Trace exact duplicate orientation-file angles once; sum their original weights. |
| `--analytic-backscatter` | none | Analytic physical return-strip mean plus full coherent numerical residual for M11 at 180 degrees. |
| `--analytic-return-order` | `K` | Return-image self order: 1–8, default 1. |
| `--haar-alpha` | none | Third Sobol coordinate for full Haar alpha. |
| `--analytic-facet-average` | none | Analytic physical components for M11 at every theta. |
| `--analytic-shadow-control` | `MODEL` | facets, circular, or off. |
| `--analytic-facet-samples` | none | Detailed orientation/angle diagnostics. |
| `--b` | `B1 B2` | Beta range for `--random`. |
| `--g` | `G1 G2` | Gamma range for `--random`. |
| `--maxorient` | `N` | Maximum adaptive orientation count. |
| `--chunk` | `N` | Chunk size for orientation/gamma processing. |
| `--coh_orient` | none | Disabled legacy mode; do not use. |
| `--pole` | none | Exact beta-pole gamma shortcut. |
| `--sym` | `Sb Sg` | Override particle symmetry. |

### Scattering grid and acceleration flags

| Flag | Arguments | Description |
|---|---:|---|
| `--grid` | `T1 T2 Nphi Nth` | Uniform theta range. |
| `--grid` | `R Nphi Nth` | Backscatter cone. |
| `--tgrid` | `FILE` | Non-uniform theta grid. |
| `--auto_tgrid` | `EPS` | Adaptive theta grid. |
| `--auto_phi` | none | Automatic phi count. |
| `--nphi` | `N` | Override phi count. |
| `--diffraction-limit-grid` | `FACTOR` | Set theta and equatorial-phi steps to `FACTOR*0.69*lambda/lmax`. |
| `--latitude-phi-grid` | none | Use a row-dependent phi count proportional to `sin(theta)`. |
| `--threads` | `N` | OpenMP worker threads. |
| `--gpu` | none | CUDA backend. |
| `--cpu` | none | Force CPU backend in GPU build. |
| `--fft` | none | cuFFT phi interpolation. |
| `--beam_cutoff` | `EPS` | Set relative beam `J` and area cutoffs. |
| `--beam_cutoff_j` | `EPS` | Skip beams by relative `|J|^2`. |
| `--beam_cutoff_area` | `EPS` | Skip beams by relative beam area. |
| `--beam_cutoff_importance` | `EPS` | Skip beams by relative `|J|^2*area`. |
| `--trace_cutoff` | `EPS` | Set trace pruning `J` and area cutoffs. |
| `--trace_cutoff_j` | `EPS` | Prune trace tree by relative `|J|^2`. |
| `--trace_cutoff_area` | `EPS` | Prune trace tree by relative area. |
| `--trace_cutoff_importance` | `EPS` | Prune trace tree by `|J|^2*area`. |
| `--trace_max_beams` | `N` | Abort the calculation after `N` beam nodes in one orientation; `0` disables. |
| `--gpu-trace-prefilter` | none | Explicitly enable the automatic batched CUDA tracing profile. |
| `--no-gpu-trace-prefilter` | none | Disable automatic CUDA facet ordering and candidate filtering. |
| `--trace_prefilter` | none | Enable CPU projected-AABB prefilter. |
| `--no_trace_prefilter` | none | Disable CPU projected-AABB prefilter. |
| `--trace_prefilter_margin` | `M` | AABB prefilter margin. |
| `--trace_prefilter_stats` | none | Print prefilter counters. |
| `-r` | `RATIO` | Beam area restriction ratio; default `100`. |

### Multi-size and multi-GPU flags

| Flag | Arguments | Description |
|---|---:|---|
| `--multigrid` | `Dmin Dmax N` | Log-spaced scan in maximum particle dimension. |
| `--multikeq` | `Kmin Kmax N` | Log-spaced scan in equivalent size parameter. |
| `--multikeq_list` | `FILE` | Exact `k_eq` values, one per line. |
| `--multigrid_parallel` | `N` | Launch scan points as child processes; `0` chooses an automatic job count. |
| `--multigrid_threads` | `N` | OpenMP threads per child process. |
| `--gpu_devices` | `LIST` | CUDA devices assigned round-robin to child processes. |
| `--multikeq_shared_batches` | none | Group nearby `k_eq` values and reuse tracing from the largest value in each batch. |
| `--multikeq_batch_ratio` | `R` | Maximum `kmax/kmin` within one shared batch; default `1.05`. |

### Output, diagnostics, and legacy flags

| Flag | Arguments | Description |
|---|---:|---|
| `-o` | `NAME` | Output path/name. |
| `--close` | none | Exit after computation. |
| `--log` | `SEC` | Progress logging interval. |
| `--checkpoint` | none | Save/resume long `--orientfile`, `--oldauto`, and `--random` runs. |
| `--save_betas` | none | Save per-beta Mueller files. |
| `--full_only` | none | Write only full Mueller output. This is the default. |
| `--noshadow_output` | none | Also write `_noshadow` Mueller output. |
| `--shadow` | none | Legacy flag; currently no effect. |
| `--shadow_off` | none | Disable shadow beam. Diagnostic use. |
| `--incoh` | none | Incoherent per-beam Mueller sum. |
| `--jones` | none | Write Jones matrices where supported. |
| `--karczewski` | none | Use Karczewski polarization matrix. |
| `--legacy_sign` | none | Use old Fresnel sign convention. |
| `--ot_phase_avg` | none | Average optical-theorem extinction over one far-reference phase period. |
| `--ot_phase_shift` | `F` | Diagnostic optical-theorem phase shift in wavelengths. |
| `--ot_ping` | `D` | Legacy far-screen optical-theorem phase rotation. |
| `--filter` | `DEG` | Restrict output to backscatter cone. |
| `--point` | none | Legacy backscatter point mode. |
| `--tr` | `FILE` | Load trajectory file. |
| `--all` | none | Calculate all loaded trajectories. |
| `--gr` | none | Output trajectory groups. |
| `--forced_convex` | none | Force convex processing. |
| `--forced_nonconvex` | none | Force nonconvex processing. |
| `--help`, `-h` | none | Print help. |
| `--help-debug` | none | Print full debug/experimental help. |

## Environment variables

Every active `MBS_*` variable is written to the run summary. Variables that
alter sampling, geometry, cutoffs, or numerical results are rejected by
default. `--allow-experimental-environment` permits them after explicit
acknowledgement and keeps their names and values in the result log. Production
runs should normally unset them. Prepared-orientation modes begin with a
16-orientation pilot, measure actual nested beam/path storage, and adapt the
next chunk to current available RAM and the limits below.

Production-use variables:

| Variable | Meaning |
|---|---|
| `CUDA_VISIBLE_DEVICES` | Standard CUDA device visibility control. |
| `OMP_NUM_THREADS` | OpenMP default thread count when `--threads` is not used. |
| `MBS_GPU_ALLOW_FALLBACK=1` | Allow old GPU-to-CPU fallback after CUDA failure. Debug only. |
| `MBS_GPU_MEM_FRACTION` | Fraction of free GPU memory allowed for internal buffers. |
| `MBS_GPU_NO_ATOMICS` | Select no-atomic (`1`) or atomic (`0`) GPU accumulation path when possible. |
| `MBS_GPU_FUSED_MUELLER` | Select fused diffraction-to-Mueller kernels when no-atomic mode is active. |
| `MBS_GPU_STAGE_MUELLER` | Enable staged per-orientation Mueller reduction when supported. |
| `MBS_GPU_NO_VERTEX_CACHE` | Debug the uncached contour path. It evaluates a midpoint phase and a sinc factor per edge to avoid loss of precision near coincident endpoint phases. |
| `MBS_GPU_COMPACT_BEAMS=0` | Disable compact packing for beams with at most 8 vertices. |
| `MBS_GPU_COMPACT_BEAM4_SPLIT=0` | Disable automatic four-vertex records for triangles/quadrilaterals. |
| `MBS_GPU_WARP_BEAMS=0/1` | Override the automatic reduction: one thread per output (`0`) or one warp per output (`1`); incoherent automatic mode also accounts for output-grid size and beams per orientation. |
| `MBS_GPU_WARP_GRID_3D=0` | Disable the 3D-grid specialization when warp reduction is active. |
| `MBS_GPU_THREAD_GRID_3D=0/1` | Override the automatically selected tiled 3D grid for the consumer thread path. |
| `MBS_GPU_TIMING` | Print CUDA timing breakdowns. |
| `MBS_GPU_BLOCK` | CUDA block size: 64 (default), 128, or 256. |
| `MBS_GPU_TRACE_OPENMP=0/1` | Disable or enable automatic CUDA tracing with multiple OpenMP workers; default `1`. |
| `MBS_GPU_TRACE_BATCH_BEAMS=N` | Override the automatic per-worker batch `ceil(512/threads)`; large values may exhaust CUDA stack memory. |
| `MBS_GPU_TRACE_INFLIGHT_BEAMS=N` | Process-wide concurrent trace-beam budget; default `512`, minimum `32`. |
| `MBS_GPU_TRACE_FULL_SORT=0/1` | Exact CUDA topological ordering; default `1`. |
| `MBS_GPU_TRACE_SORT_CACHE=0/1` | Exact ordering cache; default `1`. |
| `MBS_GPU_TRACE_LARGE_SKIP_FLAGS=0/1` | Conservative skip flags for large candidate lists; default `1`. |
| `MBS_GPU_TRACE_LARGE_THREADS=N` | Large-list CUDA block size; default `64`, supported 64/128/256. |
| `MBS_GPU_TRACE_NONBLOCKING_STREAM=0/1` | Per-worker nonblocking streams; default `1`; set `0` for serialization diagnostics. |
| `MBS_GPU_TRACE_PROCESS_LOCK=0/1` | Per-physical-GPU process lock for heavy trace batches; default `1`; set `0` only for controlled diagnostics. |
| `MBS_GPU_TRACE_TIMING=1` | Print CUDA tracing transfer and kernel timings. |
| `MBS_GPU_TRACE_VERIFY_SORT=1` | Verify CUDA facet ordering against CPU. |
| `MBS_ORIENTATION_TIMING` | Print CPU-time breakdown for rotation, tracing, and prepared-beam construction. |
| `MBS_HOST_MEM_FRACTION` | Fraction of current available host RAM for measured prepared-orientation chunking. |
| `MBS_HOST_MEM_RESERVE_MB` | Host memory reserve in MB. |
| `MBS_HOST_MEM_BUDGET_MB` | Hard host memory budget, also set for parallel children. |
| `MBS_OLDAUTO_GRID_MEM_SAFETY` | Safety multiplier for oldauto host-RAM estimate of large `theta x phi` grids; default `1.25`. |
| `MBS_OLDAUTO_BYTES_PER_GAMMA_MB` | Per-gamma prepared-beam memory estimate used by oldauto/random host-RAM guard. |
| `MBS_OLDAUTO_GAMMA_CHUNK` | Default oldauto gamma chunk before automatic memory clamping. |
| `MBS_OLDAUTO_BETA_MIDPOINT=0/1` | Use midpoint beta rings in oldauto/random quadrature. |
| `MBS_OLDAUTO_GAMMA_STAGGER=1` | Stagger gamma samples between beta rings to reduce aliasing in narrow events. |
| `MBS_FFT_PHI_FACTOR` | Override FFT reduced phi factor. |
| `MBS_FFT_THETA_FACTOR` | Override FFT theta batching factor. |
| `MBS_FFT_CHECK=1` | Enable FFT diagnostic checks. |
| `MBS_FFT_ADAPTIVE_PHI=1` | Enable adaptive reduced-phi behavior in FFT backend. |
| `MBS_GPU_MULTI=0` | Disable automatic multi-orientation GPU batching. |
| `MBS_GPU_MULTI_MAX=N` | Cap automatic GPU multi batching. |
| `MBS_GPU_GROUPS=1` | Distribute variable latitude-phi theta groups across visible GPUs. |
| `MBS_GPU_MULTI_K_FULL=0/1` | Fused direct multi-`k_eq` diffraction; automatic for supported FP64 coherent scans of 2–32 sizes. Float remains opt-in. |
| `MBS_GPU_BEAM_STATS=1` | Print GPU beam packing/count diagnostics. |
| `MBS_SHARED_BETA_GROUP=N` | Override shared-batch beta grouping. |
| `MBS_SHARED_ORIENT_CHUNK=N` | Override shared-batch orientation chunk size. |
| `MBS_PARALLEL_MEM_FRACTION` | Memory fraction used by parallel multi-size scheduler. |
| `MBS_PARALLEL_SHARED_KEQ=1` | Environment equivalent of shared `k_eq` batching. |
| `MBS_PARALLEL_KEQ_BATCH_RATIO=R` | Environment default for shared batch ratio. |

Diagnostic variables exist for FFT refinement, autofull heuristics, trace prefilters, and internal debug ranges. They are intentionally not recommended for normal production runs; inspect `grep -R "getenv(\"MBS_" src` when debugging a specific subsystem.

## Output

Main output is a whitespace-separated `.dat` file:

```text
ScAngle 2pi*dcos M11 M12 M13 M14 M21 M22 M23 M24 M31 M32 M33 M34 M41 M42 M43 M44
```

| Column | Meaning |
|---|---|
| `ScAngle` | Scattering angle theta in degrees. |
| `2pi*dcos` | Solid-angle ring weight for this theta row. |
| `Mij` | Mueller matrix elements after beam and orientation averaging. |

Common companion outputs:

| Output | Created by | Meaning |
|---|---|---|
| `_noshadow` file | `--noshadow_output` | Mueller matrix without shadow/external beam contribution. |
| `_betas/` directory | `--save_betas` | Per-beta Mueller diagnostics. |
| checkpoint files | `--checkpoint` | Resume data for long orientation-grid runs. |
| Jones output | `--jones` | Raw Jones matrices in supported PO modes. |

Warnings about optical-theorem/integral mismatch are diagnostics. For non-absorbing runs the physical absorption is fixed to zero; the printed integral characteristic is a consistency check, not a replacement for the output Mueller matrix.
