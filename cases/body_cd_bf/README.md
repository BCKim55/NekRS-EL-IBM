# Body-fitted sphere and hemisphere: C_D(Re)

Step 1 of the Pilobolus drag study: the bare sporangium as a rigid sphere or hemisphere
(d = 1, dome facing the flow, flat face downstream) in a uniform stream on a
body-fitted hex mesh, before the sap-drop shapes are added.

- Meshes: `scripts/sphere_ogrid_mesh.py --shape sphere|hemi`, written as `sphere.re2`
  (10 152 elements) and `hemi.re2` (10 584 elements).
  - Near the body: 4 spherical shells from dr1 = 0.04 d, then 2 layers blending into
    the cube [-1.5, 1.5]^3.
  - Box: x from -10 to 25, y and z from -10 to 10.
  - Hemisphere wake side: an O-grid around a box on the flat disk, first layer 0.04 d.
  - Curves: sphere faces carry Nek curve `s`, so the surface is exact at any order. On
    the hemisphere, wake-side edges on the x = 0 circles carry `m` curves to match the
    dome arcs.
  - Checks: all corner Jacobians are positive, every face is matched or has a BC, and
    `genmap` reads both meshes.
  - Slices: `docs/img/sphere_ogrid_mesh.png` and `docs/img/hemi_ogrid_mesh.png`
    (`scripts/plot_re2_slice.py`).
- Boundary IDs: 1 inlet (U = 1), 2 outlet, 3/4 slip sides (y/z), 5 body (no-slip).
- Output: `forces.dat` with t, step, C_D (total, pressure part, viscous part), C_Ly and
  C_Lz, all on the frontal area pi d^2/4.

Run directories (one per shape and Re; `body.re2` links the chosen mesh):

    ./setup.sh sphere            # sphere_re20 ... sphere_re700
    ./setup.sh hemi 100 200      # hemi_re100 hemi_re200

On Tuolumne, inside `flux alloc -q pdebug -N 1 -B ufl -t 60m`, run up to 4 at once, one
GPU each (logs in `<dir>/run.log`):

    ../../scripts/run_tuo_gpus.sh sphere_re100 sphere_re200 hemi_re100 hemi_re200

Reference C_D for the sphere (no standard correlation exists for the hemisphere):

| Re | Schiller–Naumann + Clift | White (1974) |
|---|---|---|
| 20 | 2.61 | 2.70 |
| 50 | 1.54 | 1.62 |
| 100 | 1.09 | 1.19 |
| 200 | 0.81 | 0.92 |
| 400 | 0.62 | 0.75 |
| 700 | 0.52 | 0.65 |

Flow past a sphere becomes unsteady above about Re 270, so for Re 400 and 700 average
C_D over the second half of the run. To check convergence, rerun on the same mesh with
`polynomialOrder` 5 and 9, and on a wider box (`--side`, `--xout`).

## Teardrop (streamlined tail, same frontal diameter)

`./setup.sh tear<L> [Re ...]` reuses `sphere.re2` and maps it in `usrdat2` (`tear.usr`): the front half
stays the d = 1 sphere, the rear becomes a prolate half-ellipsoid reaching x = L (L = 0.5 is the sphere),
so the frontal area and the C_D reference area are unchanged. Every GLL point moves radially,
r' = r + (R(theta) - 0.5)(1 - s)^2 with s = (r - 0.5)/2.5 up to r = 3; the map is C1 and its Jacobian
stays positive for L < 1.75 (min det 0.91 at L = 1.0, 0.79 at L = 1.5). Slices: `docs/img/teardrop_mesh.png`.
Tear runs stop at t = 40 (wall cells at the tail are thinner, so dt is smaller).

    ./setup.sh tear1.0 20 50 100 200
    ./setup.sh tear1.5 20 50 100 200

## Sporangium + attached sap ("snowman")

`./setup.sh snow<V> [Re ...]` maps `sphere.re2` in `usrdat2` (`snow.usr`) to the sporangium (d = 1) with a
sap sphere of V times its volume attached downstream: r_s = 0.5 V^(1/3), contact radius r_c = 0.55 r_s
(the gate 2 drop of `cases/sap_drop_ls`; V = 0.5 is ≈ 5.9 nL at d 282 µm, Video S3 shows ≤ 6.5 nL at 1.2 ms).
The mesh origin is the centre of the contact circle, so the sporangium centre is at x = −a and the sap
centre at x = +b (a = sqrt(0.25 − r_c²), b = sqrt(r_s² − r_c²)). Both spheres contain the origin, so the
union is star-shaped and R(e) = max(t1, t2) along each direction; the neck lies on x = 0, which is an
element face plane of `sphere.re2`, so no element straddles the corner. Same blend as the teardrop,
r' = r + (R − 0.5)(1 − s)², det = (r'/r)² dr'/dr: min 0.23 (V = 0.5) and 0.36 (V = 1), at the neck.
The wall elements at the neck have corner angles of about 26° (sporangium side) and 33° (sap side).
Frontal area and the C_D reference stay πd²/4 (the sap sphere is narrower than the sporangium).

| V | r_s | r_c | centre distance | length |
|---|---|---|---|---|
| 0.5 | 0.397 | 0.218 | 0.781 | 1.68 d |
| 1.0 | 0.500 | 0.275 | 0.835 | 1.84 d |

    ./setup.sh snow0.5 20 50 100 200
    ./setup.sh snow1.0 20 50 100 200

Slices of every mapped mesh: `scripts/plot_mapped_mesh.py out.png snow0.5 snow0.5:-0.35,0.55,-0.05,0.62 snow1.0`
(`docs/img/snowman_mesh.png`).

Results (Tuolumne pdebug, N = 7, t = 40; C_D changes < 0.05 % between t = 20 and 40, side forces ~1e-8):

| Re | snow0.5 C_D (C_D,p / C_D,v) | snow1.0 C_D (C_D,p / C_D,v) | sphere |
|---|---|---|---|
| 20 | 3.0467 (1.0258 / 2.0208) | 3.4075 (1.1037 / 2.3038) | 2.7295 |
| 50 | 1.6990 (0.6413 / 1.0578) | 1.9010 (0.6857 / 1.2153) | 1.5806 |
| 100 | 1.1306 (0.4783 / 0.6523) | 1.2643 (0.5093 / 0.7550) | 1.0906 |
| 200 | 0.7716 (0.3729 / 0.3987) | 0.8596 (0.3933 / 0.4663) | 0.7722 |

Range (d 282 µm, 10 m/s, 30°, sporangium 16.13 µg): shape only 0.70 m (snow0.5) and 0.64 m (snow1.0);
with the sap mass (5.87 / 11.74 µg of water) 0.93 m and 1.04 m, against 0.97 m and 1.19 m for the sphere
C_D with the same added mass.
