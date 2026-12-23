#!/usr/bin/env bash
# One run directory per shape and Reynolds number: <shape>_re<Re>/ with body.par (viscosity = 1/Re).
#   ./setup.sh sphere [Re ...]     ./setup.sh hemi [Re ...]     default Re: 20 50 100 200 400 700
#   ./setup.sh tear<L> [Re ...]    teardrop: sphere.re2 mapped in usrdat2 (tear.usr), rear half-ellipsoid of
#                                  length L behind the centre (L = 0.5 is the sphere), e.g. tear1.0
set -euo pipefail
cd "$(dirname "$0")"
shape=${1:?usage: ./setup.sh sphere|hemi|tear<L> [Re ...]}; shift
tail=""; mesh=$shape
if [[ $shape == tear* ]]; then tail=${shape#tear}; mesh=sphere; fi
[ -f "$mesh.re2" ] || { echo "no $mesh.re2"; exit 1; }
for re in ${@:-20 50 100 200 400 700}; do
  d=${shape}_re$re; mkdir -p "$d"
  ln -sf "../$mesh.re2" "$d/body.re2"
  ln -sf ../body.udf "$d/"
  if [ -n "$tail" ]; then rm -f "$d/body.usr"; sed "s/TAILVAL/$tail/" tear.usr > "$d/body.usr"
  else ln -sf ../body.usr "$d/"; fi
  sed "s|^viscosity = .*|viscosity = 1/$re|" body.par > "$d/body.par"
  # thinner wall cells at the tail -> smaller dt; steady C_D settles by t ~ 20
  [ -n "$tail" ] && sed -i.bak "s|^endTime = .*|endTime = 40|" "$d/body.par" && rm -f "$d/body.par.bak"
  echo "$d"
done
