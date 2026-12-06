#!/usr/bin/env bash
# Design 7.17 H: Pilobolus burst disc + tether, volume sweep (and ablations via extra args).
# Usage: run_hyp.sh outdir "V list" [extra key=value ...]
set -uo pipefail
root=$(cd "$(dirname "$0")/../.." && pwd)
o=$1; Vs=$2; shift 2
mkdir -p "$o"
P="${PFVAL:-$root/build/pfval}"
for V in $Vs; do
  tag=V${V}${TAG:-}
  echo "== disc $tag $*"
  /usr/bin/time -p "$P" sph_disc out=$o/disc_$tag.csv V=$V dx=10e-6 c0=200 scal=110.5 tend=6e-4 "$@" 2>&1 | grep -v "^it "
done
