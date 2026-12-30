# FEM beam-pair pilot

This is a pinned subset of [KirillSalnikov/FEM at 6356149](https://github.com/KirillSalnikov/FEM/tree/6356149df84ab19bb78ff038f0ac8754f288307a/src).
The upstream author is Kirill. These files and MBS-fast use the same [GNU GPL v3](../../LICENSE).
On 2026-12-30 the MBS-fast integration removed the CLI include and full-grid allocator from
`pair_average.hpp` to use bounded storage. The other headers are unmodified. To reproduce the
snapshot from a local checkout, run `python3 scripts/import_prism_pairs.py /path/to/FEM`.

The headers are used only by the CPU pilot in one C++17 translation unit. Its ray trace
constructs an auxiliary field. Production amplitudes, weights, residuals, confidence tests,
checkpoints and output continue to come from MBS-fast.
