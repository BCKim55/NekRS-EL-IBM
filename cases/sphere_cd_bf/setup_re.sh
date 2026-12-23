#!/usr/bin/env bash
# Make one run directory per Reynolds number: re20/, re50/, ... (sphere.par with viscosity = 1/Re).
#   ./setup_re.sh [Re ...]      default: 20 50 100 200 400 700
set -euo pipefail
cd "$(dirname "$0")"
for re in ${@:-20 50 100 200 400 700}; do
  d=re$re; mkdir -p $d
  ln -sf ../sphere.re2 ../sphere.udf ../sphere.usr $d/
  sed "s|^viscosity = .*|viscosity = 1/$re|" sphere.par > $d/sphere.par
done
ls -d re*
