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

    ./run_tuo.sh sphere_re100 sphere_re200 hemi_re100 hemi_re200

`run_tuo.sh` pins each run with `RUN_PREFIX="env ROCR_VISIBLE_DEVICES=<slot>"`.
Without it, an interactive flux alloc puts every task on GPU 3.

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
