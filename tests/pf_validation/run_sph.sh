#!/usr/bin/env bash
# WCSPH reference tests (sph.hpp): drop oscillation resolution study and
# Rayleigh-Plateau at the resolved and the jet scale. Usage: run_sph.sh [outdir]
set -uo pipefail
root=$(cd "$(dirname "$0")/../.." && pwd)
o=${1:-$root/build/pfval_out}
P="$root/build/pfval"
run() { echo "== $*"; /usr/bin/time -p "$P" "$@" 2>&1 | grep -v "^it "; }
run sph_drop out=$o/sph_drop_dx15.csv dx=15e-6 c0=100 tend=1.2e-3 trest=0
run sph_rp out=$o/sph_rp_R100_dx25.csv R=100e-6 dx=25e-6 c0=100 tend=2.5e-3
run sph_rp out=$o/sph_rp_R37_dx12.csv R=37.5e-6 dx=12.5e-6 c0=100 tend=8e-4
run sph_rp out=$o/sph_rp_R37_dx7.csv R=37.5e-6 dx=7.5e-6 c0=100 tend=8e-4
run sph_drop out=$o/sph_drop_dx10.csv dx=10e-6 c0=100 tend=1.2e-3 trest=0
run sph_rp out=$o/sph_rp_R100_dx12.csv R=100e-6 dx=12.5e-6 c0=100 tend=2.5e-3
echo "== done"
