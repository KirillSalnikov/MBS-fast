# Fused double-single vertex phase

The `double_single` CUDA profile (`make -C gpu fp32_ds`, binary `mbs_po_gpu_float_ds`) keeps FP32 storage and
forms the diffraction phases as pairs of FP32 numbers. This note describes the cheaper way those phases are formed
since this change, what stayed the same, and what was measured.

## What changed

For every beam and direction the kernel needs, per polygon vertex, the phasor of

    phase = A*x + B*y + common

with FP32 direction coefficients `A`, `B`, FP32 vertex coordinates `x`, `y` (already multiplied by the wave
number) and the beam-centre phase `common`. Before, this expression went through the general two-word operators
of `src/cuda/DoubleSingle.cuh`, which renormalize after every operation (about 20 FP32 operations per addition).

Now (`MbsDS::dot2`, `add_loose`, `mul_float`, `sincos_float_loose` in the same file, used by
`compute_beam_integral_ds_fused_gpu` in `src/cuda/GpuDiffraction.cu`):

- both products are taken exactly (value and FMA remainder), their high words are added by one exact TwoSum, and
  the small remainders are summed in FP32; the common phase is added the same way;
- the argument reduction subtracts `q*pi/2` with an exact FMA product and one exact subtraction, then one TwoSum;
- the sine and cosine polynomial is the one `sincos_float` already used;
- the beam-centre phase is formed from the same exact products;
- the small-phase test reuses the vertex phases that are needed anyway;
- an edge whose phase step `|C*delta|` is below 0.125 uses the half-angle quotient
  `exp(i*p)*delta*(-(z/2)*sinc(z/2)^2 + i*sinc(z))` in FP32. It has no subtraction of nearly equal phasors, so the
  former switch of all vertices of such a beam to two-word trigonometry is no longer needed.

The formula of the polygon integral, the edge selection, the singular-edge threshold and the scaling are the same.
The fused path is used for beams packed in wave-number units (the compact 3-8 vertex beams, which are nearly all
beams). Larger beams, the experimental local-phase-edges variant and every other profile keep their arithmetic.

`make -C gpu float_ds_legacy` builds the profile with the previous arithmetic as `mbs_po_gpu_float_ds_legacy`.
`--version` prints `vertex-phase-fused` for the new kernel. That token also keeps a checkpoint of the `reduced`
profile from being bridged to this kernel with an old compatibility receipt: a changed kernel needs its own
numerical check, so start such runs in a new output directory.

## Accuracy

Host test `tests/test_double_single_fused.cpp` (400000 random cases against long double arithmetic on the same
FP32 inputs): phase error below 3e-9 rad, sine and cosine error 7.9e-8 (the previous path: 8.4e-8), half-angle
quotient 1.3e-7 relative (the phasor difference it replaces: up to 7.9e-5 for steps between 1e-3 and 0.125),
strongly cancelling products 7.6e-8.

Production block replay, largest difference of any of the 16 matrix elements from the FP64 build, in units of
M11 (RTX 4070 Laptop, ka=107 hexagonal column, depth 18, no pruning, 181 x 64 directions, 64 orientations):

| Build | Kernel time | max abs(dMij)/M11 vs FP64 |
|---|---:|---:|
| FP64 `mbs_po_gpu_double` | 6222 ms | reference |
| double-single, previous arithmetic | 1076 ms | 5.6e-6 |
| plain FP32 phases (`float_consumer`) | 1663 ms | 1.5e-4 |
| double-single, fused | 471 ms | 2.7e-6 |

These are differences on identical orientations. They say nothing about the statistical error of an orientation
average, which fullauto controls separately.

## Limits

- Phases above 2^20 rad, and phases whose low word exceeds 1/16 (products far larger than the phase cancelled),
  take the general path, as before.
- The FP32 direction tables and FP32 beam geometry limit the agreement with FP64 to about 1e-6 of M11 on blocks of
  this size; the phase arithmetic itself is exact to about 1e-9 rad.
- Measured on one card and a few blocks. Check a new shape or a much larger size against the FP64 build once:
  `tools/dev/validate_gpu_blocks.sh` shows how.

## Restoring a checkpoint made with FP32 angle tables

Two choices affect reproducibility. The phase profile controls the arithmetic
of the vertex phase. The grid profile controls when the polar and azimuthal
angles are rounded. Current builds evaluate sine and cosine on double-precision
angles and store the results in the working precision. Some older FP32 builds
rounded each angle to float first. At large size parameters the change in
direction can shift the phase appreciably.

Keep the default grid for new calculations. If a saved double-single job used
the older angle tables and general two-word phase arithmetic, build its
compatibility target separately.

```sh
make -C gpu float_ds_legacy_grid
gpu/bin/mbs_po_gpu_float_ds_legacy_grid --version
```

The version line includes `-grid-fp32`. The equivalent settings for a custom
target are `GPU_PRECISION=float GPU_PHASE_TRIG=double_single GPU_DS_PHASE=legacy
GPU_PHASE_EDGES=polygon GPU_GRID_ANGLES=legacy_fp32 GPU_FAST_MATH=0`.
Use a separate object directory for each profile if you override `OBJDIR`.
The usual `float_ds_legacy` target keeps the current grid.

Replay a saved block on the original binary and the candidate. Keep the angular
rows, Sobol interval, seed, azimuth count, reflection depth, cutoff and control
weights identical. Compare all 16 elements, normalized ratios and integrals.
For a 354.8 μm hexagonal column at 0.532 μm, the maximum difference over
1597 angles and 512 orientations fell from 4.06 × 10⁻⁴ to 8.20 × 10⁻⁷ in
units of the original M11 when the original rounding was restored. This
measures agreement with one historical calculation. The statistical error
of the orientation average is a separate quantity.

The build option leaves the FullAuto checkpoint identity checks in place.
A cross-binary resume still requires the original executable, a matching
profile and a verified compatibility receipt where applicable.
