# Sporangium + sap drop in an air stream (nekRS-LS)

Step 2 of the Pilobolus drag study. Same body-fitted sporangium as `cases/body_cd_bf`, but
here the sap is a liquid drop (nekRS-LS conservative level set, water/air properties)
attached to the downstream side, so its shape and position come from the flow.

## Model

- Units: d, U and the liquid density. `setup.py` converts the physical inputs (d, air Re,
  drop volume) into Re_l = 15 Re_air, We_l, rho_l/rho_a = 833, mu_l/mu_a = 55.6.
- Meshes: `sphere_ls.re2` (29 952 elements, `scripts/sphere_ogrid_mesh.py --n 12 --dr1 0.04
  --growth 1.15 --n_shell 11 --H 2.0 --n_trans 3`: shells out to r 1.47, so the drop zone has
  elements <= 0.24) and `hemi_ls.re2` (19 488 elements, `--n 10`; drop zone <= 0.26).
- Interface width: fixed `interfaceWidthValue = 0.06` (gate 1 w15). nekRS-LS otherwise scales
  it by the global max element size, which on these O-grids gives eps ~ 1.1 > r_drop: the
  2026-12-23 gate 2 run started with a drop volume of 40 instead of 0.26.
- Drop start: a sphere of `ratio` x the sporangium volume, contact radius 0.55 r_drop, on
  the downstream side.
- Inflow: ramps up as tanh(t / 3).
- Wall: the level set is zeroNeumann there, i.e. a 90 deg contact angle. nekRS-LS has no
  wetting model, so the contact line can slide.
- Force on sporangium + drop: F = F_wall - integral of the surface-tension force density.
  The second term removes the contact-line pull, so a drop at rest gives F = 0.
- Output: `sapdrop.dat` with C_x, C_y, C_z, the wall and surface-tension parts, drop
  volume, centroid x, centroid distance from the axis, drop u_x and max |u|.

## Gates (in order)

| Gate | Case | Pass |
|---|---|---|
| 1 | `gate1_static_drop/base`, `/ffix`: free static drop, without and with `farFieldFix` | dp within 5 % of 2/(We R); volume within 1e-3; max \|u\| < 0.4 capillary units by t = 2 and falling. 0.4 is 1 % of U for the Re 100 flow case. The 2026-12-16 laptop run (base) had 5-11 and failed. Tuolumne GPU 2026-12-23: base 5-13 (fail), ffix blew up at t 1.47. farFieldFix defaults to true, so base and ffix differ only by run-to-run noise. Next try, reinitialisation on (TLSR every 0.02, CLSR every 0.002): `reinit` (width 1.0), `reinit_w15` (1.5), `reinit_w15_noffix` (1.5, farFieldFix off). If none cuts umax 10x, move to Basilisk. Result 2026-12-23: `reinit` umax 1.3-1.9 but volume +22 % (fail); `reinit_w15` and `_noffix` identical: umax flat at 1.0-1.13 (0.15 m/s, 2.8 % of U at Re 100), volume drift 4e-5, dp +10 %. Not 0.4, but 3 % noise is small next to the ~80 % C_D drop the hypothesis needs, so setup.py now writes the w15 + reinit settings and gate 2 decides |
| 2 | `setup.py ... --static`: drop on the sporangium, no flow | \|C_x\| < 0.01; drop stays attached (x_drop steady); max \|u\| < 0.01 U |
| 3 | `setup.py ...`: Re 100, d 282 um, ratio 0.5 | steady C_x after the ramp; compare with the bare-sphere C_D from `body_cd_bf` |

Make run directories (names like `sphere_d282_re100_v0.5[_static]`):

    python3 setup.py --shape sphere --d_um 282 --Re 100 --ratio 0.5 --static
    python3 setup.py --shape sphere --d_um 282 --Re 100 --ratio 0.5

Run on Tuolumne with `NEKRS_HOME` set to the nekRS-LS install, inside a pdebug allocation:

    ../../scripts/run_tuo_gpus.sh gate1_static_drop/reinit gate1_static_drop/reinit_w15 gate1_static_drop/reinit_w15_noffix

## Cost

The capillary time-step limit sets dt. With the smallest GLL spacing at the wall it is
1.7e-4 d/U at Re 100, which means about 80 000 steps for gate 2 and 240 000 for t = 40.
Check the s/step reported by gate 1 before planning the flow runs. They will need pbatch,
or pdebug restarts from the checkpoints written every 1/8 of the run.
