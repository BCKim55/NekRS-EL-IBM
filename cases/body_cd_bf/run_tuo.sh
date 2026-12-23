#!/usr/bin/env bash
# Inside an interactive flux alloc on Tuolumne: run up to 4 run dirs at once, one GPU each.
#   ./run_tuo.sh sphere_re100 sphere_re200 hemi_re100 hemi_re200
# Each run's output goes to <dir>/run.log. NEKRS_HOME and the module set must be loaded.
set -euo pipefail
cd "$(dirname "$0")"
[ $# -le 4 ] || { echo "at most 4 runs (4 GPUs per node)"; exit 1; }
slot=0
for d in "$@"; do
  RUN_PREFIX="env ROCR_VISIBLE_DEVICES=$slot" LAUNCHER="flux run -N 1 -g 1 -n" \
    ../../scripts/run_case.sh "$d" body 1 --backend HIP --device-id 0 > "$d/run.log" 2>&1 &
  echo "$d -> GPU $slot (pid $!)"
  slot=$((slot + 1)); sleep 5
done
wait
