# MBS-fast

[Reproducible hardware benchmark v1](benchmarks/hardware_v1/README.md): fixed workloads, frozen numerical references and validated equipment comparisons.

[Minute-scale GPU test](benchmarks/gpu_thermal_v1/README.md): excluded thermal warmup, full Mueller validation and measured GPU dominance.

RTX 50 / Blackwell: [one-command Linux/WSL installer](docs/INSTALL_RTX50.md) with verified CUDA downloads and native `sm_120` builds.

Light scattering by faceted particles: **physical optics (PO)** and **geometrical
optics (GO)**, with CPU/OpenMP/MPI and CUDA implementations.

For a new orientation-averaged calculation, start with **`--fullauto EPS`**.
Give the particle, refractive index, wavelength and required accuracy. The native
controller selects its numerical work, saves intermediate matrices and resumes
completed work after interruption. Python is not required for the calculation.

**`--fullauto 0.02` means 2%, not `--fullauto 2`.** This is an estimated numerical
accuracy within the selected optical model. It is not the error of PO or GO
against Maxwell's equations, and not a simultaneous 95% guarantee over a curve.

[Fullauto guide](docs/FULLAUTO.md) · [Подробная методичка](docs/FULLAUTO_RU.md) ·
[Русская HTML-методичка](docs/FULLAUTO_ADAPTIVE_RU.html) ·
[Краткие примеры HTML](docs/MINI_FULLAUTO_RU.html) ·
[Complete reference](docs/MANUAL.md) · [Справочник](docs/MANUAL_RU.md)

## Build once

Linux, GNU Make, a C++11 compiler and OpenMP are required. The CPU target also
uses Open MPI. CUDA builds require a compatible NVIDIA toolkit and driver.

```bash
# CPU: MPI-capable executable; run fullauto as one controller process.
make -C cpu -j2
cpu/bin/mbs_po_mpi --version

# NVIDIA GPU: reference FP64 build; set the actual device architecture.
make -C gpu fp64 GPU_ARCH=70 -j2
# 70: V100. 86: RTX 3080 Ti. 89: RTX 4090.
gpu/bin/mbs_po_gpu_double --version
```

For a consumer GPU, a mixed FP32 build is available. Validate its numerical
profile on representative inputs before a production campaign; orientation
statistics alone do not measure arithmetic error:

```bash
make -C gpu fp32 GPU_ARCH=86 -j2
```

See [build profiles](gpu/README.md) for precise, consumer and reduced phase
variants. More compiler flags are not needed to start fullauto.

### Accelerated FullAuto and a separate T-matrix mode

For coherent PO on an RTX 3090 Ti, build the double-single contour profile.
This uses the native FullAuto controller with its existing flags. Substitute
your compute capability for 86.

```bash
make -C gpu fp32_ds_contour GPU_ARCH=86 -j8
gpu/bin/mbs_po_gpu_float_ds_contour --method po --particle 1 1 0.7 \
    --k-eq 40 --ri 1.3116 0 --wavelength-um 0.532 --fullauto 0.04 --output results/FA40
```

For **direct coherent PO over 0–180°**, the optional
[paired-depth solver](prism/README.md) handles solid columns, plates, bullets,
droxtals and convex meshes. Its extended mode compares two depths on shared
orientations. During depth selection it adds samples only at angles where
uncertainty prevents a decision. Every output angle must then pass the
paired check. This mode requires the pinned FEM sources at build time and
runs without checkpoints.

For **solid hexagonal columns** (type 1), add `--prism-backscatter` to a
coherent PO run to sample the narrow backward peak on CPU or CUDA.
Use `--prism-azimuth` for conditional detector sampling across scattering
angles, alone or with the backward rule. Keep the same flags on resume. The
[guide](docs/PRISM_BACKSCATTER_RU.md) covers the angular window and restart rules.

For **hollow hexagonal columns** (type 10), opt into the coherent CUDA
profile with `--fullauto-hollow` and a fixed depth from 8 to 30. This example uses
the material-volume radius, a cavity depth of 0.4 times the height at each
end and a 4% pointwise sampling target on all 181 requested angles.

```bash
mkdir -p results
seq 0 180 > results/theta181.txt
gpu/bin/mbs_po_gpu_float_ds_contour --method po --backend cuda \
    --particle 10 1 0.7 48.81407483429036 --k-eq 200 \
    --ri 1.3116 0 --wavelength-um 0.532 --max-reflections 8 \
    --fullauto 0.04 --fullauto-hollow --theta-grid-file results/theta181.txt \
    --fullauto-theta-start 181 --checkpoint --output results/FA200_hollow
```

FullAuto chooses the azimuth rule unless you set `--phi-points`.
With `--fullauto-hollow`, `--fullauto-hollow-rule auto` uses a shifted
3D lattice for a fixed 16 or 64 azimuths and an Owen-scrambled Sobol net
otherwise. Select `lattice` or `sobol` explicitly to compare them.
For a deeper trace, set `--max-reflections 24`, choose a fresh output folder
and keep automatic cutoffs. The profile uses an independent sampling pilot.
For depths 9 through 30 it estimates the change from depth 4 using a relative
Jones norm threshold, then evaluates a matched unpruned correction at the
requested depth. A fixed depth needs a separate depth-convergence check.
The [hollow-column guide](docs/FULLAUTO_HOLLOW_RU.md) covers the estimator,
GPU cache, checks and limitations. The baseline command remains available
by omitting `--fullauto-hollow`.

For an **orientation-averaged Mueller matrix** in coherent PO, choose
one of three optional ways to handle the laboratory azimuth.

| Goal | Flag | What is evaluated |
|---|---|---|
| Fast FullAuto on CPU or CUDA | `--fullauto-phi-cost rows` | Select a sampled azimuth rule by the predicted work across scattering angles. Keep the final worst-angle and polarization tests. |
| Continuous azimuth mean on CPU | `--phi-fourier` | Integrate the coherent polygon fields with Fourier–Bessel coefficients and Parseval. |
| Dense azimuth accuracy on CUDA | `--phi-bandlimit` | Size a periodic quadrature for each scattering angle using the aperture diameter and the Bessel tail. |

The last two options integrate one rotation. FullAuto still samples the
other two. They work with `--fullauto`, `--so3-rule`, or
`--sobol-seed N SEED --haar-alpha`. Omit `--phi-points` or use 1 for the output slot. Use
`--theta-grid-file` to prescribe scattering angles independently of the
azimuth. [Derivation, examples and validation](docs/AZIMUTH_FOURIER_RU.md).

For a **hollow column** (`--particle 10`), FullAuto tests the oriented faces
and their visibility before using rotational symmetry. CUDA workers keep
short ray trees on the CPU and use the GPU for diffraction. On rapidly
varying grids with local sampling, CUDA can select `--fullauto-phi-cost rows`
automatically. Use `--fullauto-phi-cost peak` to rank by the worst angle.
For a comparison
of two reflection depths on identical orientations, use
[`--paired-depth`](docs/FULLAUTO.md#depth-and-cutoff-differences).

For a **reusable T-matrix** of a homogeneous faceted particle, put
`--tmatrix` first. The default SciIce column has height/vertex diameter
1/0.7, relative index 1.3116 and wavelength 0.532 µm. Choose one build.

```bash
make tmatrix-cpu -j8
cpu/bin/mbs_po_mpi --tmatrix --ka 20 --output results/T20

make tmatrix-gpu GPU_ARCH=86 -j8
gpu/bin/mbs_po_gpu_float_ds_contour --tmatrix --ka 40 --output results/T40
gpu/bin/mbs_po_gpu_float_ds_contour --tmatrix --ka 20 --particle 2 1.3 1 \
  --ri 1.3116 0.025 --abs-points all --output results/bullet20
```

**Deep internal paths.** To reduce the number of traced paths, try
`--tmatrix --depth 24 --diffraction surface-strict --trace-cutoff-jones 1e-7`
for type 1 or 10. This experimental threshold applies to the relative
squared Jones norm during tracing. The default is zero. Compare against
a smaller threshold or an uncut run at identical orders and angles.
Use a fresh output directory for each setting. See the
[depth and threshold checks](experiments/po_tmatrix/README.md#deep-paths).

**Hybrid CUDA T-matrix.** The default `--ray-model auto` uses full physical
optics (PO) for the shadow and the strongest beams of the reference SciIce
columns at ka = 20–200. Weak beams keep their phase, polarization and the
first two spatial moments of their apertures. The share of non-shadow
beam power evaluated with full PO is 99.5% at 20, 99.8% through 40 and
99.9% above 40. Other geometries and CPU runs keep full PO. For ka > 80,
use `--stream` or set the dense grid explicitly. Check the effective
profile with `--dry-run`.

For the hollow column at ka = 200, depth 8 and equal orders 336, building
the matrix on one RTX 3090 Ti took **84.0 s vs 292.0 s** for full PO.
The relative Frobenius difference of the two complex matrices was 0.970%.
This measures the effect of replacing weak apertures at fixed grids.
A power percentage alone gives no error guarantee for individual angles.

```bash
exe=gpu/bin/mbs_po_gpu_float_ds_contour
$exe --tmatrix --ka 40 --po-percent 99.9 --output results/hybrid40
$exe --tmatrix --ka 40 --ray-model po --output results/po40
python3 experiments/po_tmatrix/compare_t.py results/po40 results/hybrid40
```

[Automatic selection and overrides](docs/MANUAL.md#hybrid-apertures-on-cuda) ·
[Настройки, формулы и проверка](experiments/po_tmatrix/README.md#hybrid-apertures).

For D6h and C6v add `--compact-mirror` to keep one copy of each paired
row in `T.npz`. The file preserves floating-point differences exactly.
Repacking existing D6h matrices saved 22.5–24.4% on disk at ka = 20–80.
[Read and apply a saved matrix in panels](experiments/po_tmatrix/README.md#compact-mirror).

This mode uses Python 3.10+, NumPy and SciPy 1.15+. The GPU path also
needs CUDA 12 and CUDA-enabled PyTorch. It writes `T.npz`, `run.json` and
`mueller.csv` at 181 angles. Add `--build-only` to skip averaging,
`--mean-only` to skip saving the matrix, or `--dry-run` to inspect the grid
and block bytes. Choose a built-in shape or a closed MBS geometry with
`--particle-file FILE`. `--ri N KAPPA` accepts passive complex indices.
Automatic symmetry uses both hemispheres for bullets and the full sphere
for general particles. CUDA/SSD streaming supports the same shapes and optical
parameters. Add `--stream` to estimate storage and `--run` to build or resume.
If disk and GPU memory permit, add `--merge-remaining` to combine the remaining
field passes. The mean selects the polar block size from free memory. Use `--cache-mib` to limit
decoded packets in host RAM during repeated scans. For large streamed matrices,
`--compact-mean` reduces basis storage so more polar nodes fit in one scan.
Grid presets through ka=80 need a separate convergence check.
See [T-matrix flags and SSD streaming](docs/MANUAL.md#t-matrix-mode) ·
[Руководство](docs/MANUAL_RU.md#режим-т-матрицы) ·
[Алгоритм и проверки](experiments/po_tmatrix/README.md) ·
[Парные пути и дифракция на CPU и CUDA](docs/surface_paired_ru/).

For a **hybrid orientation mean**, build the CPU helpers and use
`--tmatrix --hybrid 0.01`. A pilot selects the control orders. Paired
scrambled Sobol samples then estimate the difference between direct PO and
the reconstructed field after conversion to Mueller matrices. The tolerance
applies to orientation sampling at fixed optical settings.
See [hybrid controls and depth checks](docs/MANUAL.md#hybrid-orientation-mean).

## First calculation: one command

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

## GPU and forward/backward cones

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

## What fullauto chooses

| Quantity | Default behavior | To fix or limit it |
|---|---|---|
| Orientation samples | Eight Owen-scrambled Sobol replicas; size-dependent start and local refinement | `--fullauto-initial N` fixes the start; `--max-orientations N` limits growth |
| Internal reflection depth | Paired search starting at 6, up to 18 | `--max-reflections N` fixes the physical target |
| Azimuth samples | Selects the cost/variance tradeoff; Haar alpha is sampled | `--phi-points N` fixes phi |
| Scattering angles | PO uses direct values on fully sampled intervals and interpolates wider gaps | `--fullauto-theta-range A B` or `--theta-grid-file FILE` |
| Interpolation | Checks interpolated rows on matched orientations with target `EPS/4` | A 2% run has a 0.5% interpolation allowance |
| Beam pruning, coherent/incoherent PO | Balanced estimator with a coupled uncut correction; completed uncut blocks remain reusable on resume | `--cutoff-profile off` disables pruning; an explicit preset changes this automatic policy |
| Analytic controls, coherent/incoherent PO | Trains and validates facet intensity controls; rejects unsuitable controls | `--fullauto-analytic-controls off` |
| Symmetry and resources | Verifies supported shape symmetries; tunes execution | Explicit flags take precedence; see the guide |

An explicit starting count is **not** a fixed final orientation count. An
explicit reflection depth **is** fixed: the default depth search is disabled.
Final checks may report that this fixed depth is insufficient; they do not
silently replace it. Reaching a resource cap is not convergence.

Sobol is the current production default and the practical starting choice for
our completed campaigns. Its advantage depends on shape, size and angles;
there is no claim that it beats every quadrature on every particle.

## Read the result and resume

| File | Meaning |
|---|---|
| `fullauto_status.json` | Controller state, selected parameters and last published accuracy |
| `intermediate_current.json` | Latest published matrix snapshot, including unfinished calculations |
| `mueller_fullauto.dat` | Full requested-angle matrix; inspect status before treating it as final |
| `mueller_evaluated.dat` | Directly evaluated angles |
| `mueller_fullauto_annotated.csv` | Matrix with direct/interpolated provenance and error estimates |
| `execution_progress.json` | Current worker activity; activity does not constitute a new accuracy estimate |
| `fullauto_history.jsonl` | Parameter choices, refinements and execution events |
| `controller_command.json`, `jobs/`, `adaptive_checkpoint.tsv` | Saved recipe and reusable work; retain the complete output directory |

To resume, run **the same command with the same binary and output directory**.
Completed blocks are reused automatically. An interrupted unfinished block may
be repeated. Rebuilding a binary changes its identity; cross-version recovery
requires an explicitly tested compatibility receipt, not merely the same CLI.
See [recovery](docs/FULLAUTO.md#results-and-recovery) for services and compatible upgrades.

## Geometrical optics

```bash
cpu/bin/mbs_po_mpi --method go --backend cpu \
  --particle 1 100 50 --ri 1.3116 0 --wavelength-um 0.532 \
  --fullauto 0.02 --output results/column_go
```

GO integrates alpha analytically and estimates finite solid-angle bins. Its
forward/backward delta contributions are separate integrated matrices. It does
not use PO's cubic theta interpolation or analytic facet controls. Optional
[GO mirror reduction](docs/GO_MIRROR.md) and
[audited balanced cutoffs](docs/GO_BALANCED.md) have explicit applicability
checks. They are not automatically interchangeable with PO settings.

## Other workflows

- [Fixed orientations, legacy grids, material/particle options](docs/MANUAL.md).
- [CPU extinction only](docs/EXTINCTION_ONLY.md): compute forward optical-theorem
  extinction without an angular Mueller grid. This is not a full albedo solver.
- [Multisize phase cache](docs/DIFFRACTION_OPT_20260907.md): reuse direction-independent
  beam phases in a direct FP64 size scan. Fullauto runs one size per controller;
  do not combine it with legacy size-scan flags.
- Generated `--help` and `--help-debug` list accepted arguments. The fullauto
  guides explain which options are automatic, fixed, unsupported or diagnostic.

## Verification and release

```bash
make test
make test_sanitize
make docs
# On an NVIDIA host, also run the hardware gate:
make test_cuda
```

Rebuilding the manuals requires Pandoc, XeLaTeX, fontconfig and the CMU fonts.
`make docs` regenerates the fullauto HTML/TeX from the maintained Markdown
guides before compiling the English and Russian PDFs.

Fullauto, GO mirror/balanced, extinction-only and multisize integration checks
are described in the [release preparation notes](docs/releases/v2.0.0-preparation.md).
Record the exact commit, binary `--version`, hardware, commands and tolerances.
A successful build or text merge is not a numerical release validation.

The publish workflow requires an annotated version tag and matching release
notes. Development `main` is identified by its commit; a prepared 2.0 codebase
is not a published `v2.0.0` until the release checks and tag are complete.

## Method, provenance and license

MBS-fast develops the original [MBS-raw](https://github.com/Heart-Under-Blade/MBS-raw)
implementation. For MBS-1 cite D. N. Timofeev, A. V. Konoshonkin and N. V. Kustova,
*Modified Beam-Splitting 1 (MBS-1) Algorithm for Solving the Problem of Light
Scattering by Nonconvex Atmospheric Ice Particles*, Atmospheric and Oceanic
Optics 31(6), 642–649 (2018), [DOI](https://doi.org/10.1134/S1024856018060179),
and the exact MBS-fast tag or commit. [GPLv3 license](LICENSE).
# Ускоренная арифметика для RTX

Для RTX 3080 Ti доступна сборка `make -C gpu fp32_ds GPU_ARCH=86`;
для RTX 5080 — `GPU_ARCH=120`. Она использует две FP32 в чувствительных
частях дифракционного ядра и сохраняет FP64 в трассировке.
[Команды, измеренная точность и восстановление fullauto](docs/DOUBLE_SINGLE.md).

## Staged pruning and checkpoint upgrades

PO supports `--fullauto-cutoffs staged --orientation-pipeline`. The paired
fast/balanced/unpruned correction retains the unpruned expectation. See
[the staged pruning guide](docs/STAGED_CUTOFF_RU.md) for measured timings,
accuracy limits, and certified continuation of existing checkpoints.

### Feeding the GPU and sharing a workstation

CUDA physical optics starts fullauto with overlapping CPU beam preparation
and device diffraction. On eligible columns and plates the controller can
use two persistent workers on the same GPU. See `gpu_workers_decision.json`
for the actual choice and `execution_progress.json` for aggregate phase
times. Worker wait times overlap across processes. Their sum does not
measure how long the device was idle.

Set `MBS_GPU_STREAM_BEAMS=1` to test smaller initial batches and adapt
later batches to the observed preparation delay. This setting is optional.
Keep it the same when resuming. It was useful on a 3090 Ti column test.
Leave it unset on droxtals unless a local timing comparison supports it.
The orientation sequence, memory guard and convergence tests are unchanged.

```bash
seq 0 180 > theta181.txt
MBS_GPU_STREAM_BEAMS=1 gpu/bin/mbs_po_gpu_float_ds \
  --backend cuda --method po --particle 1 1.4285714285714286 1 \
  --ri 1.3116 0 --wavelength-um 0.532 --k-eq 200 \
  --theta-grid-file theta181.txt --fullauto 0.04 --checkpoint \
  --fullauto-checkpoint-seconds 300 --close --output results/column200
```

Use `--checkpoint` for jobs you plan to resume. In memory mode it requests
a snapshot every 300 seconds unless you set another interval. With the
Zstandard runtime installed, fullauto writes a lossless V3 checkpoint and
appends only changes at each save. It keeps separate seed estimates, sample
ranges and paired corrections. V1 and V2 remain readable. Reading V3 requires
`libzstd`. Keep the entire output directory and a backup before upgrading.
See [checkpoint verification and offline compression](docs/FULLAUTO_RU.md#проверка-и-упаковка-остановленного-расчёта).

The default keeps the checkpoint after convergence. To reclaim space on
success, add `--fullauto-delete-checkpoint` to a checkpointed run. Fullauto
verifies the published matrix, integrals, parameters and status on disk first.
Interrupted, failed, depth-fallback and unconverged runs keep recovery data.
Deleting the checkpoint precludes continuing that sampling history.

With memory storage and periodic checkpoints enabled, a scheduler can create
`results/column200/yield_after_checkpoint`. The controller publishes a durable
snapshot at the next safe transaction boundary and returns **75**. Remove the
marker and repeat the original command to continue. Only completed worker
transactions are reusable. An in-flight request may be repeated. Check
`fullauto_status.json` for `converged` before using the final matrix.
