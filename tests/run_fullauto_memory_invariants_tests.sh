#!/usr/bin/env bash
set -euo pipefail
task_root="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
task_output="${1:?Pass a new output directory}"
mkdir -p "$task_output/bin"
task_output="$(cd "$task_output" && pwd)"
test ! -e "$task_output/fixture" || { echo "Use a new output directory" >&2; exit 1; }
"${CXX:-g++}" -std=c++11 -O1 -ffunction-sections -fdata-sections \
    -I"$task_root/src" -I"$task_root/src/cuda" \
    "$task_root/tests/fullauto_memory_invariants_probe.cpp" \
    "$task_root/src/RunConfig.cpp" "$task_root/src/AdaptiveConfig.cpp" \
    -Wl,--gc-sections -ldl -pthread -o "$task_output/bin/probe"
"$task_output/bin/probe" "$task_output/fixture" > "$task_output/result.log" 2>&1
cat "$task_output/result.log"
"${CXX:-g++}" -std=c++11 -O2 "$task_root/tests/test_incremental_checkpoint.cpp" \
    -ldl -pthread -o "$task_output/bin/incremental"
"$task_output/bin/incremental" "$task_output/incremental.bin"
"${CXX:-g++}" -std=c++11 -O2 "$task_root/tests/test_checkpoint_clone.cpp" -ldl -pthread -o "$task_output/bin/clone"
mkdir -p "$task_output/clone"
"$task_output/bin/clone" "$task_output/clone"
"${CXX:-g++}" -std=c++11 -O2 "$task_root/tests/test_checkpoint_backing.cpp" -ldl -pthread -o "$task_output/bin/backing"
mkdir -p "$task_output/backing"
"$task_output/bin/backing" "$task_output/backing"
if [[ $(stat -f -c %T "$task_output") == btrfs ]]; then
    "${CXX:-g++}" -std=c++11 -O2 "$task_root/tests/test_checkpoint_clone.cpp" -DMBS_TEST_CLONE_FAILURE -Wl,--wrap=ioctl -ldl -pthread -o "$task_output/bin/clone-failure"
    "$task_output/bin/clone-failure" "$task_output/clone"
    "${CXX:-g++}" -std=c++11 -O2 "$task_root/tests/test_btrfs_checkpoint_pressure.cpp" \
        -Wl,--wrap=fstatvfs,--wrap=ioctl -ldl -pthread -o "$task_output/bin/btrfs-pressure"
    "$task_output/bin/btrfs-pressure" "$task_output/pressure.bin"
fi
"${CXX:-g++}" -std=c++11 -O2 "$task_root/tests/test_packed_checkpoint.cpp" -ldl -pthread -o "$task_output/bin/packed"
mkdir -p "$task_output/packed"
"$task_output/bin/packed" "$task_output/packed"
"${CXX:-g++}" -std=c++11 -O2 "$task_root/tests/test_backing_volume.cpp" -ldl -pthread \
    -Wl,--wrap=statvfs,--wrap=fstatvfs -o "$task_output/bin/backing-volume"
"$task_output/bin/backing-volume" "$task_output/volume.bin"
"${CXX:-g++}" -std=c++11 -O2 "$task_root/tests/test_checkpoint_short_io.cpp" -ldl -pthread \
    -Wl,--wrap=write,--wrap=pwrite,--wrap=pread -o "$task_output/bin/short-io"
"$task_output/bin/short-io" "$task_output/short-io.bin"
"${CXX:-g++}" -std=c++11 -O2 "$task_root/tests/test_fullauto_worker_log.cpp" -o "$task_output/bin/worker-log"
"$task_output/bin/worker-log"
