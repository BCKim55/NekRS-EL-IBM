#!/usr/bin/env bash
# Build the case's ppiclF library and run the case with nekRS.
#
#   scripts/run_case.sh <case dir> <casename> [nranks] [extra nekrs args]
#
# NEKRS_HOME must point at a nekRS install built from external/nekRS.
# LAUNCHER (default "mpirun -np") is prefixed to the rank count, e.g.
#   LAUNCHER="flux run -g 1 -n" on a flux cluster,
#   LAUNCHER="srun -n" on slurm.
# RUN_PREFIX goes between the launcher and nekrs, e.g. RUN_PREFIX="env ROCR_VISIBLE_DEVICES=2"
# pins a 1-GPU run to GPU 2 (flux in an interactive Tuolumne alloc puts every task on GPU 3).
set -euo pipefail

root=$(cd "$(dirname "$0")/.." && pwd)
case_dir=$(cd "$1" && pwd)
casename=$2
nranks=${3:-1}
shift $(( $# < 3 ? $# : 3 ))

: "${NEKRS_HOME:?set NEKRS_HOME to the nekRS install}"
# one build dir per case: cases/a/b -> build/a_b (so two "hires" cases do not collide)
rel=${case_dir#"$root"/cases/}; rel=${rel#"$root"/}
build="$root/build/${rel//\//_}"
mkdir -p "$root/build"

if [ -f "$case_dir/user_routines/PPICLF_USER.h" ]; then
  "$root/scripts/build_ppiclf.sh" "$case_dir/user_routines" "$build" > "$build.ppiclf.log" 2>&1 \
    || { tail -30 "$build.ppiclf.log"; exit 1; }
  source "$build/udf.env"
else
  # device-only case (src/elgpu.hpp): no ppiclF
  export NEKRS_UDF_INCLUDES="$root/src;$case_dir"
  export NEKRS_UDF_LIBS=""
fi

cd "$case_dir"
# nekRS rebuilds the UDF only when the .udf changes, not when libppiclF.a does
rm -rf .cache/udf
${LAUNCHER:-mpirun -np} "$nranks" ${RUN_PREFIX:-} "$NEKRS_HOME/bin/nekrs" --setup "$casename.par" "$@"
