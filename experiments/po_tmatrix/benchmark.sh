#!/usr/bin/env bash
# Run from the MBS-fast root. Requires prebuilt po_cuda and mbs_po_gpu_float_ds.
set -euo pipefail
root=${1:?Usage: bash experiments/po_tmatrix/benchmark.sh NEW_FOLDER}
test -x gpu/bin/mbs_po_gpu_float_ds && test -x experiments/po_tmatrix/po_cuda || {
    echo 'Build the FullAuto and T-matrix executables first.' >&2
    exit 1
}
mkdir -- "$root"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=8 OMP_WAIT_POLICY=PASSIVE
seq 0 180 > "$root/theta181.txt"
timed_run() {
    local name=$1
    shift
    /usr/bin/time -f 'real %e rss_KiB %M' -o "$root/$name.time" "$@" > "$root/$name.log" 2>&1 || {
        tail -n 25 "$root/$name.log" >&2
        return 1
    }
    echo "$name $(cat "$root/$name.time")"
}
project_matrix() {
    local name=$1 ka=$2
    shift 2
    timed_run "$name" python3 -u experiments/po_tmatrix/run_cuda.py "$root/$name" --ka "$ka" "$@"
}
for ka in 40 80; do
    tag="FA${ka}_0.01"
    timed_run "$tag" gpu/bin/mbs_po_gpu_float_ds --method po --backend cuda \
        --particle 1 1.4285714285714286 1 --k-eq "$ka" --ri 1.3116 0 --wavelength-um 0.532 \
        --theta-grid-file "$root/theta181.txt" --fullauto 0.01 --max-reflections 8 --threads 8 \
        --fullauto-max-rounds 128 --checkpoint --fullauto-checkpoint-seconds 90 --output "$root/$tag"
done
project_matrix fine40 40 --lin 232 --lout 72 --nt 300 --nphi 600 --nout 76
project_matrix fine80 80 --lin 296 --lout 132 --nt 360 --nphi 720 --nout 140
project_matrix verify40 40 --lin 280 --lout 78 --nt 360 --nphi 720 --nout 84 --mean-only
project_matrix verify80 80 --lin 344 --lout 144 --nt 420 --nphi 840 --nout 150 --chunk 1024 --mean-only
python3 experiments/po_tmatrix/report.py "$root/fine40" "$root/fine80" \
    --fullauto "$root/FA40_0.01" "$root/FA80_0.01" --verify "$root/verify40" "$root/verify80" \
    --pdf "$root/MBS-fast-GPU.pdf" --csv "$root/comparison.csv"
