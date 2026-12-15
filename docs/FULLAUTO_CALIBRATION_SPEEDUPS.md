# Cheaper fullauto calibration: shared phi requests, rows growing together, narrower phi re-check

Three changes to the fullauto controller. None changes an accuracy check: they change which worker requests are
sent and when, so a run can take another valid sampling path, and every path still has to pass the same checks.
Each has a switch back to the old behaviour. Measured on the README column (`--particle 1 5 2 --ri 1.3116 0
--wavelength-um 0.532 --fullauto 0.05`), RTX 4070 Laptop GPU, double-single build, two GPU workers, interleaved
whole runs of the old and new build.

## 1. One worker request for all phi candidates (`src/FullAutoSharedPhi.inc`)

Phi selection ran 8 training and 8 validation requests per azimuth candidate (up to 7 candidates), each tracing
the same orientations again. The worker's azimuths are p*2pi/N with no offset, so for power-of-two candidates the
grid of a smaller rule is every k-th point of the largest one, and a request with `--phi-subrules` (already in the
worker) writes every smaller rule's output from the same cells, equal to a separate request up to rounding.

- Validation scrambles 2-7 of all candidates come from one batch at the largest candidate.
- Each candidate's price still comes from its own two standalone requests (validation scrambles 0 and 1, time x
  4), run as their own batches, so no timed request shares the GPU with a request at the largest candidate.
- Training is planned per candidate: shared among the candidates the score floor cannot yet rule out, when one
  batch at their largest rule is not dearer than training alone.
- The shared requests are ordinary cached jobs whose receipt lists the `phi_N` files; the splits stay in memory.
- `MBS_FULLAUTO_PHI_SHARED=0` restores one request per candidate and scramble; a run keeps the setting it started
  with (`phi_shared_request_v1.txt`).
- Measured: median 44.0 -> 36.0 s (4 of 5 rounds faster); per-candidate statistics in FP64 equal to 3.2e-15.

## 2. Rows that need more samples grow together (`src/FullAutoWork.inc`)

A theta row that grows to 512 orientations per seed switches to the cutoff-corrected estimator (pruned balanced
child plus a small unpruned correction). The first time that happened at a depth pair, the scheduling forecast had
no timing for a balanced child there, so the round was unpriced, and `BoundRoundWork` grows only one cohort in an
unpriced round. On the README column three backward rows failed the prefix-stability check in the same round but
were grown in three separate rounds, each re-tracing 8 x 512 orientations.

- The forecast now prices a balanced child (role 1, and role 3 of the staged policy) from the unpruned physical
  command at the same depths, an upper bound because pruning only removes beams. Only when balanced correction is
  on, which implies an unpruned physical command.
- Measured: median 35.2 -> 30.9 s (5 of 5), production rounds 6 -> 4; FP64 run 18 -> 8 rounds. The answer is
  another valid path (6.5e-5 of M11 from the old one: one row ends with 256 instead of 512 orientations at one
  level).

## 3. Narrower phi re-check at the chosen depth (`Calibrate` in `src/FullAuto.cpp`)

After the depth is chosen, fullauto re-chooses phi at that depth on the working theta grid among previous,
previous/2, previous*2 and the minimum (about 8.5 s of a 31 s run: a shared batch at previous*2, four timing
pairs, training).

- previous*2 is left out when the calibration just before ruled it out by its score floor. In 139 saved runs it
  was ruled out there 129 times and came back to win the re-check once, in a near tie; doubling phi costs
  relatively more at the deeper depth (price ratio phi(2p)/phi(p): median 1.26 at the first depth, 1.75 at the
  re-check depth, over 128 pairs).
- It is evaluated after all when the kept candidates give no resolved winner, or all fail the analytic-mean
  screen. A joined rosette keeps its tiled path (the drop is skipped when it would turn that path off;
  it needs three candidates). Only the startup re-check narrows; later re-calibrations (mirror failure, cutoff audit
  failure, analytic-control fallback) search all four, and the evidence is cleared after the startup block.
- `MBS_FULLAUTO_PHI_RECHECK_NARROW=0` restores the four candidates. The setting is kept per run in
  `phi_recheck_narrow_v1.txt`, a plain file written during Init before `configuration.txt` exists, so an
  interrupted run resumes with it; it is off for a compatible resume of an older run; the variable itself is not
  part of the environment fingerprint.
- Measured: median 30.8 -> 27.8 s (5 of 5 rounds faster); FP64 equal to 4.9e-16 where the rule did not fire; a
  cube (`examples/cube.particle`, Dmax 5 um, 10%) 13.2 -> 12.5 s with the same answer to 2e-8. Checked also: a
  build forced to take the fallback, a stopped `--checkpoint` run resumed with the receipt, and a changed switch
  refused on resume.

## Checks

CLI tests (271) and the cutoff/staged probes pass after each change. In the same rounds on a busy laptop, the
README column took 148.7 s median with the upstream double-single build of 2026-12-10 and 38.7 s with all changes
of the speed-up fork (27.8 s on a quiet laptop).
