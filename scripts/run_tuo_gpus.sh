#!/usr/bin/env bash
# Inside an interactive flux alloc on Tuolumne: run up to 4 case directories at once, one GPU each.
#   scripts/run_tuo_gpus.sh <dir> [<dir> ...]
# The casename is taken from the one *.par in each dir; output goes to <dir>/run.log.
# NEKRS_HOME (nekRS or nekRS-LS install) and the module set must be loaded.
# Each run is pinned with RUN_PREFIX="env ROCR_VISIBLE_DEVICES=<slot>": without it an interactive
# flux alloc puts every task on GPU 3.
set -euo pipefail
root=$(cd "$(dirname "$0")/.." && pwd)
[ $# -ge 1 ] && [ $# -le 4 ] || { echo "usage: $0 <dir> ... (1 to 4 dirs)"; exit 1; }
slot=0
for d in "$@"; do
  d=$(cd "$d" && pwd)
  par=$(ls "$d"/*.par); [ "$(echo "$par" | wc -l)" -eq 1 ] || { echo "$d: need exactly one .par"; exit 1; }
  casename=$(basename "$par" .par)
  RUN_PREFIX="env ROCR_VISIBLE_DEVICES=$slot" LAUNCHER="flux run -N 1 -g 1 -n" \
    "$root/scripts/run_case.sh" "$d" "$casename" 1 --backend HIP --device-id 0 > "$d/run.log" 2>&1 &
  echo "$d ($casename) -> GPU $slot, pid $!"
  slot=$((slot + 1)); sleep 5
done
wait
