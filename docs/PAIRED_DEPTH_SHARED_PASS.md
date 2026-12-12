# One diffraction pass for both depths of a paired request

A paired-depth request (`--max-reflections N --paired-depth M`, M < N) returns the Mueller matrix at both depths
on the same orientations. Fullauto uses such requests for its depth differences, and in saved production runs
they are most of the diffraction time.

## What was wasteful

The beams of the lower depth are a subset of the beams of the upper depth: those with at most M internal
reflections, plus the external (shadow) beam. The tracer nevertheless ran the complete diffraction twice: once
over all beams for depth N, and again over the subset for depth M.

Measured on the CPU plate block (ka=40 plate, depths 14 and 12, 211 x 32 directions, 32 orientations, 2 threads,
baseline binary): paired request 14.1 s of diffraction; depth 14 alone 6.9 s; depth 12 alone 3.0 s.

## What happens now (CPU backend)

For every orientation whose lower beam set is a filtered copy of the upper one (`PreparedOrientation::
lowerSharesUpper`, the normal case):

- coherent PO: the field of the lower beams is summed, its Mueller matrix goes to the lower depth, then the
  remaining beams are added to the same field and the complete field gives the upper depth;
- incoherent PO: the per-beam Mueller sums of the lower beams go to the lower depth and are added to the sum of
  the remaining beams for the upper depth.

`HandlerPO::HandleBeamsToLocal` takes a `PairedDepthSelect` argument (All, Lower, Extra) for this. The rule that
selects the lower beams is the one the tracer already used to build the lower set.

Orientations whose two depths need different pruning maxima are prepared separately, as before, and keep the
second pass. `MBS_PO_PAIRED_SEPARATE=1` restores two passes everywhere.

## Result

Same block, 4 threads: diffraction 6.5 s before, 4.3 s after. Both output files agree with the baseline to
1e-15 of M11 (the lower depth sums the same beams in the same order; the upper depth sums the same beams in a
different order).

## CUDA backend

`HandlerPO::TryHandleOrientationsToLocalGpuPaired` (src/cuda/GpuDiffraction.cu) runs one direct CUDA call over the
upper-depth orientations of a batch and adds two matrices: the upper depth to the usual accumulator and the lower
depth to a second one.

- Packing: inside every bucket of an orientation (beam4 triangles and quads, beam8, generic beams over 8 vertices)
  the lower beams come first, in the same vertex-count order as a plain packing of the lower set, then the
  remaining beams. The beams are selected by index while counting and packing; no `PreparedBeam` is copied.
  `pairedSplit` holds four split positions per orientation; `beamOffsets4Quad` holds the first lower quad.
- Kernel: `diffraction_grid_mueller_paired_kernel<Grid3D, Fixed34, HasGeneric>`, one thread per (orientation,
  direction). It sums the lower ranges of all buckets, adds the Mueller matrix of that partial field to the lower
  output, adds the remaining ranges to the same field and adds the Mueller matrix of the complete field to the
  upper output. The per-beam evaluation is the one of the plain kernel for the same packing
  (`diffraction_grid_mueller_full48_kernel` without generic beams, `diffraction_grid_mueller_mixed8_kernel` with
  them). The plain kernels are unchanged.
- Tracer (`processBlock` in src/scattering/TracerPOTotal.cpp): a batch of the upper GPU loop whose orientations
  all have `lowerSharesUpper` is offered to the paired call; the lower GPU loop then skips those orientations and
  adds the shared lower sum. With `MBS_GPU_TIMING=1` every shared batch prints
  `GPU timing paired shared pass ...`; the run prints `Paired depth CUDA diffraction: shared pass
  orientations=N separate lower pass orientations=M`, and `_phase_timings.tsv` has the same two counts.

The shared pass is used only when all of these hold; otherwise the batch keeps the two plain passes, with the
plain kernels, and its numbers do not change:

- coherent PO, no no-shadow output, no FFT phi path, no per-orientation diagnostics (analytic facet samples or
  analytic control), no resident GPU tracing, `MBS_PO_PAIRED_SEPARATE` not set;
- every orientation of the batch has `lowerSharesUpper`, and every beam fits the CUDA aperture representation;
- single device, no pack cache token, no analytic packing overlap;
- the batch would use the split beam4+8 thread-reduction layout without generic (over 8 vertex) beams, not a
  warp, staged-Mueller, segmented or non-compact kernel. Batches with generic beams keep two passes: the paired
  kernel's generic variants exist but were not run against FP64 (on the built-in droxtal and bullet, the batches
  that had generic beams did not share anyway).

The resident GPU tracer (`HandleResidentConvexGpu`) still runs two passes.

Measured on the local RTX 4070 Laptop GPU (tools/dev/c4_cycle.sh, sum of the `kernels=` timing lines, same binary
with and without `MBS_PO_PAIRED_SEPARATE=1`):

| Block | Binary | Orientations | Two passes | Shared pass |
|---|---|---|---|---|
| col107_bal (depths 18/16) | FP64 | 256 | 8931 ms | 4528 ms |
| plate40_gpu (depths 14/12) | FP64 | 512 | 23647 ms | 14131 ms |
| col107_bal | FP64 | 64 | 2149 ms | 1082 ms |
| plate40_gpu | FP64 | 64 | 2971 ms | 1792 ms |
| col107_bal | float_ds | 64 | 200 ms | 132 ms |
| plate40_gpu | float_ds | 64 | 209 ms | 161 ms |

FP64: both output files of both blocks agree with the frozen FP64 baseline binary within 6.5e-16 of M11 (the
baseline itself repeats only to about 3e-16, because the kernels add orientations with atomics). float_ds: the
difference from the FP64 baseline is the same with and without the shared pass (3.0e-6 and 8.6e-7 of M11).

Notes from the review (2026-12-11):

- The shared kernel evaluates every beam with the helper that the plain kernel uses for the upper batch's layout.
  When the upper batch contains beams with more than 8 vertices, its 5-8 vertex beams go through the mixed8 helper.
  In the double-single build that helper uses the general (not the fused) phase arithmetic. A lower beam may
  therefore be evaluated with slightly different single-precision rounding than in a separate lower pass. The set
  of beams is the same; FP64 and the other profiles are not affected (there the two helpers differ only by
  multiplications by exactly 1).
- `pairedLowerDiffractionSeconds` (`_phase_timings.tsv`) now counts only the orientations that still need a
  separate lower pass. The time of the shared pass is part of the upper diffraction time.
- A paired packing invalidates the plain pack cache before it touches the host staging buffers.
