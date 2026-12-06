#!/usr/bin/env bash
# Build the particle-only cohesion validation driver against a case's libppiclF.a
# (the production elibm_ContactForce). Usage: tests/pf_validation/build.sh [ppiclF build dir]
set -euo pipefail
root=$(cd "$(dirname "$0")/../.." && pwd)
pp=${1:-$root/build/pilobolus_launch_sap/ppiclF}
gf=$(dirname "$(gfortran-16 -print-file-name=libgfortran.a)")
OMPI_CXX=${OMPI_CXX:-g++-16} mpic++ -I"$root/tests/pf_validation" -O3 -fopenmp -std=c++17 "$root/tests/pf_validation/pfval.cpp" \
  "$pp/source/libppiclF.a" "$pp/3rd_party/gslib/lib/libgs.a" -lmpi_mpifh -L"$gf" -lgfortran \
  -o "${PFVAL_OUT:-$root/build/pfval}"
echo "built ${PFVAL_OUT:-$root/build/pfval}"
