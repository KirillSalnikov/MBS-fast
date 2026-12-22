# CUDA GPU build

This directory builds the CUDA binary. The GPU backend is enabled by default in
this build, so `--backend cuda` is not required. Use `--backend cpu` only when
you deliberately want the CPU backend from the GPU-capable binary. The legacy
`--gpu` and `--cpu` switches remain accepted.

For automatic orientation averaging, use fullauto:

```bash
make -C gpu fp64 GPU_ARCH=70 -j2  # V100; use 86 for RTX 3080 Ti
CUDA_VISIBLE_DEVICES=0 gpu/bin/mbs_po_gpu_double \
    --method po --backend cuda --particle 1 5 2 \
    --ri 1.3116 0 --wavelength-um 0.532 \
    --fullauto 0.02 --output results/gpu_fullauto
```

`0.02` requests a 2% numerical tolerance. Fullauto selects Sobol sample counts,
reflection depth, phi and theta work. Repeat the same command to resume.
See [automatic operation and GPU assignment](../docs/FULLAUTO.md),
[подробная методичка](../docs/FULLAUTO_RU.md).

### Double-single contour profile

```bash
make -C gpu fp32_ds_contour GPU_ARCH=86 -j8
gpu/bin/mbs_po_gpu_float_ds_contour --method po --particle 1 1 0.7 \
    --k-eq 40 --ri 1.3116 0 --wavelength-um 0.532 --fullauto 0.04 --output results/FA40
```

The opt-in `GPU_DS_APERTURE=contour` build requires FP32, double-single
fused phases, polygon edges and `GPU_FAST_MATH=0`. Compact coherent
apertures use analytic sinc products for centred parallelograms and a
contour sum with precomputed small-phase moments for other polygons.
The reference DS target and its objects keep their original names.
Compare against `fp32_ds` on representative inputs using separate result
directories. Check all Mueller entries relative to the reference M11.

The [T-matrix build](../docs/MANUAL.md#t-matrix-mode) produces this binary
and the additional Jones and polar workers. The Python dependencies are
specific to `--tmatrix`.

For a directly specified orientation/angular grid:

```bash
make -C gpu fp64 -j2
gpu/bin/mbs_po_gpu_double --method po --backend cuda \
    --particle 1 10 10 --refractive-index 1.3116 0 \
    --wavelength-um 10 --max-reflections 2 --sobol 256 \
    --scattering-grid 0 180 48 180 --threads 4 \
    --output results/gpu_example --close
```

Adaptive pilot diffraction uses the same CUDA Mueller kernel as the final
calculation. Parameter candidates are compared on the full Mueller matrix; the
GPU does not use a separate lower-accuracy convergence criterion.
`N_phi` is the laboratory-alpha quadrature implemented through scattering
azimuth. Body-axis symmetry is already applied to gamma and cannot generally
reduce `N_phi` for tilted particles; `--alpha-points` and `--adaptive-alpha`
are descriptive aliases, not extra approximations.

The Makefile auto-detects the NVIDIA compute capability with `nvidia-smi`.
If detection is unavailable it builds for `sm_86`. That fallback is not a
claim that `sm_86` is the best or supported target for every GPU. Query the
deployment GPU and override the architecture explicitly, for example:

```bash
make -C gpu -j GPU_ARCH=86
```

Object directories include architecture, precision, fast-math, and MPI state.
Run `make -C gpu clean` when changing the CUDA toolkit or host compiler.

Other precision variants:

```bash
make -C gpu fp32       # gpu/bin/mbs_po_gpu_float
make -C gpu fp64       # gpu/bin/mbs_po_gpu_double
make -C gpu fp32_fast  # gpu/bin/mbs_po_gpu_float_fast
make -C gpu fp64_fast  # gpu/bin/mbs_po_gpu_double_fast
```

`fp32`/`float` and `fp64`/`double` are accepted aliases. Invalid precision and
fast-math values stop at Makefile parsing instead of silently selecting a
different arithmetic type. The default is the FP64 reference build without
`--use_fast_math`; the `_fast` targets enable that CUDA option explicitly.
FP32 stores diffraction-beam geometry, Jones sums, and Mueller output in FP32.
Visibility/topology tracing, optical paths, absorption, cancellation-prone
polygon moments, and the common beam-centre phase remain FP64. The precise FP32
profile also constructs and evaluates vertex phases in FP64; the consumer
profile uses FP32 vertex-phase arithmetic and `sincosf`. The binary reports
these choices in `--version`.

Verify the host-side profile after each rebuild:

```bash
gpu/bin/mbs_po_gpu_double --version  # fp64-diffraction-storage
gpu/bin/mbs_po_gpu_float --version   # fp32-diffraction-storage
```

`unknown-precision` is rejected by supported CUDA builds and indicates a stale
or externally built binary.

Objects are written under `gpu/build/`, so this build does not conflict with
the CPU MPI/OpenMP build.

For supported averaged coherent PO paths, one process automatically partitions
an orientation batch across visible GPUs. Use `CUDA_VISIBLE_DEVICES=0,1`, set
`MBS_GPU_MULTI=0` to disable this behavior, or set `MBS_GPU_MULTI_MAX=N` to cap
the device count. Process-parallel size scans are a separate mechanism driven
by `--scan-jobs` and `--gpu-devices`.

Variable-azimuth `--diffraction-autofull`/`--oldauto` calculations can instead
schedule independent theta work groups on the visible GPUs in one process:

```bash
CUDA_VISIBLE_DEVICES=0,1,2,3 \
MBS_GPU_GROUPS=1 MBS_GPU_MULTI_MAX=4 \
gpu/bin/mbs_po_gpu_double [other options]
```

This mode shares prepared orientations in host memory and allocates one CUDA
diffraction workspace per device. It currently requires direct diffraction
(no FFT interpolation) and no theta-zone beam filtering. Packed beams, weights,
and orientation offsets are uploaded once per orientation chunk and cached in
each worker's device workspace while its theta groups are processed.

For diffraction-kernel profiling, `MBS_GPU_TIMING=1` reports the selected path
and stage timings.

The precise direct-diffraction path keeps phase construction and trigonometry
in FP64. The consumer profile keeps the internal-beam centre phase in FP64 but
forms the coordinate-dependent part of each vertex phase in FP32. For the
normal polygon branch, the centre phase is folded into the
already required vertex phasors, so it does not require a separate `sincos`.
The vertex phase also reuses the previously formed diffraction coefficients
`A` and `B` as `k*A*x + k*B*y`.  Both transformations are algebraically exact;
the rare small-phase moment branch still evaluates and applies its common
phase explicitly.

Treat CPU double and CUDA FP64 results as the numerical reference, and calibrate
FP32 and fast-math builds on the same particle, orientation mode, angular grid,
and convergence limits before production use.

CUDA runtime errors stop the process by default. This is intentional: otherwise
an invalid GPU build can silently fall back to CPU and ruin speed measurements.
For debugging only, set `MBS_GPU_ALLOW_FALLBACK=1` to restore the old fallback
behavior.
# Профиль для потребительских RTX

`make -C gpu fp32_ds GPU_ARCH=86` из корня проекта собирает
`gpu/bin/mbs_po_gpu_float_ds`: чувствительные операции используют две FP32,
а трассировка сохраняет FP64. Для RTX 5080 задайте `GPU_ARCH=120`.
Сборка запрещает fast-math и имеет отдельный каталог объектов.
Подробности, измерения и ограничения: [DOUBLE_SINGLE.md](../docs/DOUBLE_SINGLE.md).
