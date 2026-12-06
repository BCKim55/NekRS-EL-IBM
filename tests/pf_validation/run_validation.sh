#!/usr/bin/env bash
# SPH sheet-model validation, design 7.17: V1 Taylor-Culick, V2 drop on a small target.
# Usage: run_validation.sh [outdir]
set -uo pipefail
root=$(cd "$(dirname "$0")/../.." && pwd)
o=${1:-$root/build/pfval_out/v}
mkdir -p "$o"
P="$root/build/pfval"
C="scal=110.5"
run() { echo "== $*"; /usr/bin/time -p "$P" "$@" 2>&1 | grep -v "^it "; }
for n in 2 3 4 6 8; do
  run sph_tc out=$o/tc_h$n.csv dx=10e-6 h=$(python3 -c "print($n*10e-6)") c0=50 tend=3e-4 $C
done
for r in 20 30 40; do
  dx=$(python3 -c "print(3.7e-3/$r)")
  run sph_impact out=$o/imp_We810_r$r.csv d0=3.7e-3 u0=4.0 dx=$dx c0=60 Tend=0.8 $C
  run sph_impact out=$o/imp_We410_r$r.csv d0=3.7e-3 u0=2.8 dx=$dx c0=60 Tend=0.8 $C
done
echo "== done"
