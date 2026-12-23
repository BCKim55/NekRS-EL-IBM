#!/usr/bin/env bash
# One run directory per shape and Reynolds number: <shape>_re<Re>/ with body.par (viscosity = 1/Re).
#   ./setup.sh sphere [Re ...]     ./setup.sh hemi [Re ...]     default Re: 20 50 100 200 400 700
set -euo pipefail
cd "$(dirname "$0")"
shape=${1:?usage: ./setup.sh sphere|hemi [Re ...]}; shift
[ -f "$shape.re2" ] || { echo "no $shape.re2"; exit 1; }
for re in ${@:-20 50 100 200 400 700}; do
  d=${shape}_re$re; mkdir -p "$d"
  ln -sf "../$shape.re2" "$d/body.re2"
  ln -sf ../body.udf ../body.usr "$d/"
  sed "s|^viscosity = .*|viscosity = 1/$re|" body.par > "$d/body.par"
  echo "$d"
done
