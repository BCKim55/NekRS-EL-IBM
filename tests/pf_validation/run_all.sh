#!/usr/bin/env bash
# Particle-only cohesion validation suite (single process, OpenMP, no fluid).
# Usage: tests/pf_validation/run_all.sh [outdir] [extra key=value for every test]
set -uo pipefail
root=$(cd "$(dirname "$0")/../.." && pwd)
o=${1:-$root/build/pfval_out}; shift || true
mkdir -p "$o"
P="$root/build/pfval"
run() { echo "== $*"; /usr/bin/time -p "$P" "$@" 2>&1 | grep -v "relax t"; }
# run sphere out=$o/sphere.csv "$@"
run drop out=$o/drop.csv R=6 eps=0.2 tend=1.5e-3 "$@"
run rp out=$o/rp_R4.csv R=4 tend=1.5e-3 "$@"
run rp out=$o/rp_R1.5.csv R=1.5 tend=1.5e-3 "$@"
run rp out=$o/rp_R0.5.csv R=0.5 kR=0.697 tend=1.0e-3 "$@"
run sheet out=$o/sheet_mono.csv spacing=1.0 layers=1 tend=3e-4 "$@"
run sheet out=$o/sheet_mono16.csv spacing=1.6 layers=1 tend=3e-4 "$@"
run sheet out=$o/sheet_3l.csv spacing=1.0 layers=3 tend=3e-4 "$@"
run collide out=$o/collide.csv R=3 "$@"
run cloud out=$o/cloud.csv R0=10 phi0=0.2 tend=1e-3 "$@"
echo "== done"
