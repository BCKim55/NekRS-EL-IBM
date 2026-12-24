#!/usr/bin/env bash
# One run directory per shape and Reynolds number: <shape>_re<Re>/ with body.par (viscosity = 1/Re).
#   ./setup.sh sphere [Re ...]     ./setup.sh hemi [Re ...]     default Re: 20 50 100 200 400 700
#   ./setup.sh tear<L> [Re ...]    teardrop: sphere.re2 mapped in usrdat2 (tear.usr), rear half-ellipsoid of
#                                  length L behind the centre (L = 0.5 is the sphere), e.g. tear1.0
#   ./setup.sh snow<V> [Re ...]    sporangium + attached sap sphere of V x its volume (snow.usr), e.g. snow0.5
set -euo pipefail
cd "$(dirname "$0")"
shape=${1:?usage: ./setup.sh sphere|hemi|tear<L>|snow<V> [Re ...]}; shift
usr=""; mesh=$shape
if [[ $shape == tear* ]]; then usr="tear.usr TAILVAL ${shape#tear}"; mesh=sphere; fi
if [[ $shape == snow* ]]; then usr="snow.usr VOLVAL ${shape#snow}"; mesh=sphere; fi
[ -n "$usr" ] && read -r ufile ukey uval <<< "$usr"
[ -f "$mesh.re2" ] || { echo "no $mesh.re2"; exit 1; }
for re in ${@:-20 50 100 200 400 700}; do
  d=${shape}_re$re; mkdir -p "$d"
  ln -sf "../$mesh.re2" "$d/body.re2"
  ln -sf ../body.udf "$d/"
  if [ -n "$usr" ]; then rm -f "$d/body.usr"; sed "s/$ukey/$uval/" "$ufile" > "$d/body.usr"
  else ln -sf ../body.usr "$d/"; fi
  sed "s|^viscosity = .*|viscosity = 1/$re|" body.par > "$d/body.par"
  # thinner wall cells at the tail/neck -> smaller dt; steady C_D settles by t ~ 20
  [ -n "$usr" ] && sed -i.bak "s|^endTime = .*|endTime = 40|" "$d/body.par" && rm -f "$d/body.par.bak"
  echo "$d"
done
