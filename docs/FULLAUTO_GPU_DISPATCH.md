# Moving a CUDA checkpoint between cards

For an existing result, keep its original command, output path and `--fullauto-gpus` list. Add `--fullauto-resume-compatible OLD_BINARY --fullauto-dispatch-gpus 0` to run its saved work on visible GPU 0 only. The compatible binary must be the supported original executable that created the checkpoint. The CUDA precision, compiler and backend profile must match.

`--fullauto-dispatch-gpus` accepts 1–8 worker slots. A repeated visible index shares a GPU and requires an explicit per-worker `--fullauto-dispatch-threads` budget. It changes worker placement and concurrency only. It leaves the saved estimator, execution recipe, sampling, optical settings and cache identities unchanged. `fullauto_parameters.json` records the original `selected_gpus` and the actual `dispatch_gpus` and `active_worker_slots`; `worker_start` events record the actual card. Both process and persistent workers obey the override.

Use ordinary `--fullauto-gpus 0` for a new single-card calculation. Dispatch override requires compatible resume. Stop the former controller before starting its replacement. Never run two controllers on the same output directory. Changing cards does not accelerate each task by itself; independent tasks can overlap CPU preparation and GPU processing, and throughput must be measured.

## Equal CPU pools for independent cards

`--fullauto-dispatch-threads 16` fixes the CPU beam preparation and analytic-mean pools to 16 threads in CUDA PO fullauto. This is a placement override: saved sampling, native identities and the original accumulation thread setting stay intact. It applies to new work after cache lookup, so completed blocks remain reusable. On a fresh calculation it conflicts with explicit `--threads`, `--po-prepare-threads` and `--analytic-mean-threads`; choose one policy. On a verified compatible resume, it can explicitly replace the old preparation and mean pools while retaining the original command and checkpoint identity. Automatic preparation profiling cannot replace this explicit choice. The selected saved mean count remains in `analytic_mean_threads`; `effective_analytic_mean_threads` and `dispatch_threads` record the actual override. Native `command.args` and `worker_start` record actual preparation/mean counts. Existing results need `--fullauto-resume-compatible OLD_BINARY` and an accepted compatibility receipt for the exact binaries.

### CPU preparation memory on compatible resume

Use `--fullauto-dispatch-host-mib 4096` with `--fullauto-dispatch-threads 16 --fullauto-dispatch-gpus 0` on a compatible single-worker CUDA PO resume when the old worker RAM allowance constrains the trace team. Reserve that amount in the external scheduler in addition to the controller's own memory. Confirm that the node has enough free RAM above its reserve. The limit applies to the child process, including its working set and scratch estimates. Small packets and uneven work can still use fewer threads.

Keep the original controller environment, including `MBS_HOST_MEM_BUDGET_MB`, for checkpoint validation. Only the worker gets the explicit dispatch allowance. The controller checks the requested allowance against the per-worker budget and the live host reserve at dispatch validation. The child continues to check the reserve during preparation. The allowed range is 64 to 1048576 MiB subject to both bounds. FullAuto records `dispatch_host_mib` in the parameters, status, and worker resource fields when supplied. Repeat the flag on later resumes to retain the override. Omitting it preserves the original behavior.


A thread count does not reserve cores. For four queues on a 64-core EPYC, assign disjoint 16-core CPU affinity masks in each systemd service, for example `CPUAffinity=0-15`, `16-31`, `32-47`, `48-63`. Check the physical-core/SMT topology first; these masks assume SMT siblings are 64-127. Services and future children inherit the mask. Avoid setting OpenMP binding on the controller: binding its main thread to one core before fork can restrict a child to that core. Resource sharing with unrelated services is still possible. Measure the resulting GPU waits and wall times; 16 threads is an explicit allocation, not a guarantee of optimal speed.

For three simultaneous queues on a 12-core host, start by budgeting four physical cores per queue. Do not give each queue the entire host. An explicit saved `--threads 2` disables automatic enlargement; changing only the service's affinity will not enlarge that preparation pool. Conversely, requesting eight preparation threads while retaining an affinity mask covering two cores will not provide eight cores. Check both the native command and `/proc/PID/status` (`Cpus_allowed_list`). Compare aggregate completed orientations per second and numerical differences, not GPU utilization alone.

The 2026-11-04 benchmark used a copied production block for a 125.9 µm column, two theta rows and 64 phi points. Keeping `--threads 2` and changing only preparation from two to four threads reduced processing time from 1.101 to 0.607 seconds for 4096 orientations, and from 0.190 to 0.096 seconds for 512. The maximum difference over all 16 elements was 2.85e-8 times M11. These are isolated block measurements under the observed background load, not a measured whole-campaign speedup.

### Reuse the second direction of a short CUDA request

Set `MBS_FULLAUTO_PRODUCTIVE_PADDING=1` to enable this scheduling option for coherent PO on nonconvex particles. It defaults to off. When all eight production scrambles already contain one direction of a two-direction request, the controller can use the second slot for another direction that still needs orientations to reach the required minimum. The two directions must have the same current orientation count, depth and azimuth sampling, and must be within one degree of each other.

The controller logs the selected directions as `prefix_padding`. It assembles the requested matrix from sample-matched rows. With analytic controls, reuse requires a shared reference grid. The controller carries the quadrature bound for each selected direction when the source provides it. For older summaries it retains the maximum bound of the source packets. Paired-depth requests, controls with independent reference grids, and partially completed scramble sets use their original grid.

## Sparse coherent packets on a joined bullet rosette

With `--po-trace-backend cpu`, the native coherent joined-rosette worker
now uses CPU facet selection by default. Diffraction stays on CUDA.
`--gpu-trace-prefilter` explicitly requests CUDA facet ordering. A compatible
legacy fullauto resume keeps the original ordering. Fresh fullauto runs
already select the CPU facet path automatically in this case.

If the live packet has fewer orientations than CPU preparation threads,
the compact tracer can split independent root facets among spare threads.
This is enabled for coherent, unpaired joined rosettes at depth 12 or more,
with fine scheduling, CUDA diffraction and no automatic GPU prefilter or
hybrid tracer. At most four lanes share an orientation, subject to the
thread limit and the scratch estimate. Use `MBS_ROSETTE_ROOT_SPLIT=0`
for a control run. A single orientation still has one statistical weight.

In the consumer FP32 double-single phase build, the scalar kernel can use
more partial Jones fields for a small angular grid with many apertures.
The partial complex fields are summed before forming the Mueller matrix.
The temporary storage for this path is capped at 32 MiB. If the wider
launch cannot grow the buffer within the device budget, the previous
segment plan is retained. Changes in addition order can affect rounding.
The logs from `MBS_GPU_TIMING=1` give the segment count.

The following test replays four angles from an actual uncut correction
with 64 orientations. It compares all 16 elements, both scaled by the
reference M11 and normalized by each calculation's own M11.

```bash
python3 tests/check_cpu_rosette_packets.py /path/to/mbs_po_gpu_float_ds --full
```

The measured wait for preparation is a subset of the wall time. CPU work
can overlap CUDA work. Check `pipeline_wait_for_prepared` in the phase
timings before attributing a slow request to the CPU. Measure board power
separately. GPU utilization alone does not quantify useful throughput.

### Sharing a trace across angular refinement groups

The default scheduler can reuse the same orientation packet across additional
active rows for coherent, sampled CUDA PO on nonconvex particles (up to 512
requested angles, excluding joined rosettes). It needs a local angular cache,
a work queue, incremental evaluation, an active producer pipeline and a common
reference grid when using analytic controls. It observes broad first-round
packets with at least four different production seeds. The lower median
of `rows * min(1, trace_time / diffraction_time)`, multiplied by 0.75
and capped at 96, bounds the new packet width. Unmeasured cases keep
the original requests. Explicit orientation block sizes take priority.

Only active rows of similar demand on the very same Sobol interval can be
added. The controller skips partially covered packets. It never counts an
extra row as a passed convergence check or increases the statistical budget
because it is cheap to obtain. The event `trace_row_reuse` records this work.
Use `--fullauto-work-queue off` to disable queuing and this extension.

For automatic row pricing on a hollow column, a one-point azimuth rule
can be a poor estimate of the cost of the other rules. If the first
timing gate would reject the shared parent, the controller times the
widest rule on the same two independent validation seeds as usual. These
two results can be reused during calibration. For $K$ candidates, the
additional price ceiling is $0.8(14/15)[(K-1)\min(t_1,t_K)+t_K]$,
where the two times are per seed, excluding control setup. Sharing saves
14 standalone jobs per candidate and requires 15 parent jobs. Every
subrule must still pass the matrix and ratio comparisons. The
`phi_shared_gate` events include both timings and the resulting ceiling.

### Optional scheduling for already requested groups

For local coherent CUDA runs on nonconvex bodies, set
`MBS_FULLAUTO_PRODUCTIVE_PADDING=1` before launch to reuse ray tracing
across compatible rows. Use the same setting when resuming an existing run.
This option requires an active work queue and the angular cache. With analytic
controls, a common reference grid for the mean is required.

After at least four timed worker blocks, the round scheduler checks the
fraction of processing time spent waiting for prepared beams. At 35% or
more, it can add complete groups of directions that the current error
estimator already requested. Every new row has to match an existing level,
azimuth rule, Sobol interval and residual allocation. Independent scrambles
and all checks of the matrix are preserved. Different native commands still
use their own execution identities. The scheduler never submits a duplicate
orientation just to raise device power.

The same opt-in also lets cutoff window growth
(`MBS_FULLAUTO_EMBEDDED_PREFIX_GROWTH=1`) recover a full or half Sobol
interval from multiple angular grids. This covers unpaired correction
legs with up to 256 requested directions and 32 sources. The controller
requires exact angle coverage, the same native profile, seed, interval,
depth and matching control weights on the retained rows. A duplicate
direction has one owner. Projected area and extinction are counted once
per orientation interval. Missing coverage falls back to native work.

With an explicit dispatch thread override, the preparation and analytic
mean pool widths may change. Accumulation threads still have to match.
A previous executable also requires a verified compatibility receipt for
the exact executable hashes and identical build profiles. Cross-phase
compatibility alone is insufficient. The `cutoff_window_union` event
records the source count and saved orientations for one correction leg.

#### Intermediate builds

A long run can contain rows from several compatible restarts. To reuse a
native cutoff window from an intermediate build, certify it directly against
the current build with the same native profile. Compare the same physical
inputs, angular grid, controls and Sobol interval, including all 16 Mueller
elements, normalized ratios and integrals. Keep the two original-to-build
`.native-compatibility.tsv` receipts. A chain of tests alone is insufficient.

An installer can place `<executable>.native-windows.tsv` beside the current
executable. The first line is the hexadecimal FNV-1a 64-bit digest of all
remaining bytes, including newlines. The second line is
`FULLAUTO_NATIVE_WINDOWS_V1`. Each subsequent line has seven whitespace-separated
fields, in this order.

1. Digest of the original executable supplied to `--fullauto-resume-compatible`.
2. Digest of the current executable.
3. Digest of the common `--version` output starting at the first newline,
   including that newline and all trailing bytes. Compare the three profiles
   byte for byte before issuing the receipt.
4. Digest of the intermediate executable.
5. Absolute path of that intermediate executable as used by the worker.
6. Absolute path of the direct intermediate-to-current test report.
7. Digest of the test report.

Use the same digest format throughout. Paths in the receipt must contain
no whitespace. This is a trusted installation file. No executable named
by the checkpoint is launched to discover its profile. A missing receipt,
changed file or mismatched profile prevents the extra reuse. The controller
reports the number of admitted intermediate builds as
`certified_cutoff_sources` in `binary_compatibility_resume.json`.

#### Recent wait measurements

Dense grids can hide waits on short requests. The scheduler also tracks
requests of up to 32 directions among the last 96 native completions. It
compares packets with the same depth and azimuth count, a stable producer
count and widths within a factor of two. At least four blocks, two distinct
seeds and one second of measured processing time are required. The larger
of this local fraction and the cumulative fraction sets the width cap for
that interval. A new process starts with an empty history.

The ordinary policy caps each interval at 24, 64, 128 or 256 requested rows for
measured waits starting at 35%, 50%, 65% or 75% respectively. The scheduler
limits the union to 256 rows. It first tries the widest eligible group and
can make up to eight further forecast probes to refine a narrower choice.
It must keep the same number of native jobs and save at least 15% relative
to the combined forecasts for separate passes. Added time must stay below
one quarter of the separate cost. The next publication stays within the
larger of the advisory target and the original packet forecast, plus up to
12% of the original packet or 10% of the advisory target, whichever is
smaller. These bounds apply to forecasts. They do not guarantee elapsed time.
A shortened prefix step keeps its shorter sampling interval and gets no
extra time allowance. The same restriction applies when only a subset
of the next round has a known price. The selected, additional and joint
packets must all have measured cost models. An unpriced packet cannot be
admitted by this rule.

With an explicit `--fullauto-dispatch-threads`, the scheduler can first
try directions for which the prefix check already requested more samples.
At 50% wait or above it can combine up to 128 such rows per interval.
The cap for the union is still 256. The full forecast must be known, the
prefix step must be unchanged and the joint packet must fit the normal
1800 worker-second budget. The packet must save at least 15% over separate
passes and add at most 80% of the standalone cost of the new rows. Both
estimates include all eight seeds and correction legs.

This decision uses measured pipeline wall time at the current producer
count. It requires two widths differing by at least a factor of two, at
least 12 directions at the wider setting and four common production seeds.
The narrow packets must have spent at least half the measured time waiting.
The model compares the same depth, azimuth rule, controls, kernel and
cutoff role. It uses zero-offset, unpaired native packets with at least
64 orientations and sample counts within a factor of eight of the request.
It charges the slowest mean wall time per orientation among replicated
widths. Beyond the reference width it scales only the consumer time that
was spent outside the wait. The estimate includes a 15% margin and never
extends beyond four times that width or 128 rows. Uncalibrated legs retain
the ordinary forecast. This changes scheduling only.

The controller also compares starting with the leading error cohort and
finishing its compatible prefix first. This order must advance more
requested rows without splitting a coupled output or adding jobs across
the two partitions. Deferring other work requires at least a 5% forecast
saving on the same union of requests. If a single direct row outranks a
previously admitted output stencil, the planner keeps the stencil in the
round and fills only the leader's matching intervals. The receipt reports
these preserved groups in `trace_pack_retained_cohorts`. Check
`trace_pack_from_leading_cohort`, `trace_pack_prior_partition_seconds`,
`trace_pack_proposed_partition_seconds`, `trace_pack_required_only` and
`native_jobs_priced_from_packet_rates` in the round receipt.

Inspect `trace_pack_extra_rows`, `trace_pack_cohorts` and
`trace_pack_wait_fraction` in `round_work_limit.json`. Compare
`trace_pack_aggregate_wait_fraction` and `trace_pack_recent_wait_fraction`
to distinguish the two time windows. A null recent value means the
matching sample was insufficient. The
`trace_pack_base_seconds`, `trace_pack_apart_seconds` and
`trace_pack_combined_seconds` fields are model predictions. Use worker
phase timings to measure the actual change. A pilot, a fixed small set of
directions or a previously committed packet can still use a narrow grid.

### Required rows at the same final base count

For a coherent joined rosette with automatic depth selection and
`staged-trace`, a 4× growth request can end at the same count as a 2×
request. With productive padding enabled, the local single-GPU planner
can include the latter on the former's base trace. It keeps the leading
stencil, residual counts, fixed azimuthal rule and higher levels intact.
This path needs separate depths, a pipelined kernel, explicit dispatch
threads and the same cache and control rules as above. It admits only
independent rows already required by the prefix check. All eight previous
estimates must exist and the requested target must be missing for all
eight scrambles. The ordinary cutoff window checks still decide reuse.

For each active fast and balanced main term, measure the wait on narrow
packets with the same worker placement, count and profile. Require at
least four scrambles and at least 50% wait. For a width W and measured
wall and non-wait times per orientation t and c, the capacity is bounded
by min(4W, 0.8 W min(t, t_narrow) / c, 64). A wider sample from a matching
second half or full window must have at least four common scrambles and
its cost per orientation must be within a factor of 1.25 of the narrow
window. Intersect the limits for both main terms. Limit a window that
can reuse its first half to 32 rows.

Reprice all terms, even when an unrelated depth in the unbounded proposal
lacks a price. Keep the forecast job count unchanged. Stay within the
round budget, or within 120% of the original cost if the selected work
already exceeds it. Inspect `required_base_trace_rows`,
`required_base_trace_windows`, `required_base_before_seconds` and
`required_base_after_seconds` in the round receipt. Compare elapsed time
over the same requested rows, including all signed corrections.

### Expensive interpolation knots

The same opt-in scheduling mode can defer growth of the longest base
prefix for a failing interpolated output. This is a local incremental
decision for three to five knots using the same azimuthal rule. All
prefixes must be powers of two with room to double. The maximum length
must reach 4,096 and at least four times the minimum. At least two knots
continue growing. Prior requests from other tests remain in force.

For each retained knot form the centered eight-scramble vector of the
weighted base contribution. For a ratio with current value `r`, project
each sample onto `Mij - r M11` before centering. Let `u` be the sum for
the knots to grow and `v` the total centered vector over the full stencil
and all levels. The sum of the individual omitted norms must be at most
`0.05 ||v||`. With `a = 1 - 1/sqrt(2)` the predicted variance reduction
`(2 a dot(u,v) - a² dot(u,u)) / 7` must retain at least 95% of the
positive full-stencil gain. Both choices need measured cost profiles and
the shorter proposal must cost at most 70% of the full proposal.

The solver still recomputes the complete interpolant and its intervals
from all eight sets. This forecast never certifies a row. The columns
`deferred_norm_fraction`, `retained_gain_fraction`,
`scheduled_worker_seconds` and `deferred_theta_ids` describe each such
decision before merging requests and enforcing the round time budget.
