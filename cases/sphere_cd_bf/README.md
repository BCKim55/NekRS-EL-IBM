# Body-fitted sphere: C_D(Re) validation

Step 1 of the Pilobolus drag study: a rigid sphere (d = 1) in a uniform stream on a
body-fitted hex mesh, to check the drag before adding the sap drop shapes.

- Mesh: `scripts/sphere_ogrid_mesh.py` (cubed-sphere O-grid, 4 spherical shells from
  dr1 = 0.04 d, 2 transition layers to the cube [-1.5, 1.5]^3, box x [-10, 25], y, z
  [-10, 10]; 10 152 elements). Sphere faces carry Nek curve `s`, so the surface is
  exact at any polynomial order. Checked: positive corner Jacobians, conforming faces,
  `genmap` reads it (11 652 unique vertices). Slice: `docs/img/sphere_ogrid_mesh.png`
  (`scripts/plot_re2_slice.py`).
- Boundary IDs: 1 inlet (U = 1), 2 outlet, 3/4 slip sides (y/z), 5 sphere (no-slip).
- Output: `forces.dat` (t, step, C_D, pressure and viscous parts, C_Ly, C_Lz).

Run (one directory per Re):

    ./setup_re.sh                 # re20 re50 re100 re200 re400 re700
    LAUNCHER="flux run -g 1 -n" ../../scripts/run_case.sh re100 sphere 1

Reference C_D (sphere correlations):

| Re | Schiller–Naumann + Clift | White (1974) |
|---|---|---|
| 20 | 2.61 | 2.70 |
| 50 | 1.54 | 1.62 |
| 100 | 1.09 | 1.19 |
| 200 | 0.81 | 0.92 |
| 400 | 0.62 | 0.75 |
| 700 | 0.52 | 0.65 |

Re >= ~270 is unsteady: average C_D over the last half of the run. Convergence: rerun
with polynomialOrder 5 and 9 (same mesh), and with a wider box (`--side`, `--xout`).
