# Design notes

## 1. Coupling (ppiclF on CPU, host-staged)

nekRS owns the fluid on the device; ppiclF owns the particles on the host.
Two layers:

- `src/ppiclfCoupler.hpp` — thin helpers: pass the local nekRS mesh as
  ppiclF's overlap mesh, hand fields over for interpolation, read projected
  fields and particles. nekRS's element layout (`Nelements` blocks of `Nq^3`,
  i fastest) equals ppiclF's `(LEX,LEY,LEZ,NEE)`, so nothing is reordered.
  `PPICLF_LEX` must equal `polynomialOrder+1`; `PPICLF_LEE` must cover the
  local element count *and* every element ppiclF ships to a rank's bin.
- `src/elibm.hpp` (`elibm::Coupling`) with the ppiclF user routines
  `src/ppiclf_user_elibm.f` — the EL + IBM model below. A case only sets array
  sizes in its `PPICLF_USER.h` and includes `src/PPICLF_ELIBM.h`.

### Particles

ppiclF carries two kinds of particles (`rprop(JTYPE)`):

- **EL point particles**: Schiller–Naumann drag on the interpolated fluid
  velocity, gravity, and soft-sphere contact with other EL particles (ppiclF's
  binned neighbour search, `InitNeighborBin`) and with IBM bodies (direct loop;
  bodies are few). The drag reaction goes to the fluid.
- **IBM surface markers**: Fibonacci points on each sphere, moved rigidly with
  their body (snapped to the exact rigid position after every step). Each
  exerts the explicit direct-forcing force of NekIBM (`ibm_f_marker`),
  `f = rho_f dV (u_body - u)/dt`, on the fluid.

The body state (centre, velocity, angular velocity, rotation matrix) is
replicated on every rank in C++ and handed to Fortran each step. Bodies follow
Uhlmann (2005) with the internal fluid taken as rigid:
`(rho_b - rho_f) V dU/dt = -sum f + F_contact + (rho_b - rho_f) V g` and
`0.4 (rho_b - rho_f) V R^2 dw/dt = -sum r x f`.

Contact is a linear spring–dashpot along the normal; the dashpot is set from
the restitution coefficient for an isolated binary impact. The contact time
`pi sqrt(m_eff / k_n)` usually needs a smaller dt than the fluid, so particles
can take `substeps` per fluid step (fluid frozen). The EL particle stores the
contact force it receives from bodies (`rprop(JC*)`); summed over sub-steps it
is the impulse the bodies receive back.

### Fluid side

After the particle step `ppiclc_solve_Project` re-projects with the final state
(ppiclF's own last projection is one RK stage stale) onto seven fields:
EL force, IBM force, `phi_p`. Then

- momentum: `FU = F_EL / (1 - phi_p) + F_IBM`, a force per unit volume
  (`sumMakef` uses `JW * FU`), through `nrs->userSource`;
- continuity (`qtl`): `div u = -(1/phi_f) (D phi_f/Dt)`, `phi_f = 1 - phi_p`,
  with a backward difference in time and `opSEM::strongGrad`, through
  `nrs->userDivergence`. In a closed or fully periodic domain its volume mean is
  removed (it must integrate to zero).

IBM markers project with `phi_p = 0`: bodies are resolved, not volume-filtered.

### Time integration of the source

nekRS extrapolates explicit terms to t^{n+1} (EXT2: `2 E^n - E^{n-1}`) and its
BDF2 integrates them half a step late; together that is second order for the
smooth EL drag, which is passed through unchanged. For the IBM direct forcing,
a proportional controller on the marker slip, the extrapolation doubles the
gain: with gain `G` the slip obeys `z^2 - (1 - 2G) z - G = 0`, unstable at
`G = 1` (root -1.618). So the IBM part is written as
`E^n = (F - sum_{s>=1} c_s E^{n-s}) / c_0` with nekRS's current `c_s`
(`fluid->o_coeffEXT`), which makes the step apply exactly `F`; the slip then
decays as `(1 - G)^n`, stable for `0 < G < 2`.

### IBM gain and stability

The controller gain is what spreading then interpolating returns at a marker.
A Gaussian sheet integrates across the surface to `1 / (sqrt(2 pi) sigma)`,
so the marker volume is (surface share) x `sqrt(2 pi) sigma` (gain 1). Using the
grid spacing `h` instead, as Uhlmann does for his narrower delta, gives gain
`h / (sqrt(2 pi) sigma)` = 0.39 here and lingering slip.

The explicit body update adds a second constraint: the fluid shell the markers
drive, `rho_f A sqrt(2 pi) sigma`, must be lighter than the body's excess mass
`(rho_b - rho_f) V`, otherwise a change in body velocity is fed back amplified
each step. For a sphere: `rho_b / rho_f > 1 + 3 sqrt(2 pi) sigma / R`.
`elibm::Coupling::initialize` aborts below it (the collision demo at
`rho_b / rho_f = 2` < 2.28 diverged within 30 steps; 4 runs cleanly).

## 2. ppiclF findings

Found while verifying `cases/rotation_tracer` and `cases/settling_twoway`; fixes live
in `patches/ppiclF/`.

| # | Issue | Effect | Status |
|---|---|---|---|
| 1 | `-DPPICLC` renames routines to their C labels, breaking ppiclF's own internal calls (`InitParticle` → `AddParticles`) | UDF fails to `dlopen` | worked around: build without it, wrap in `src/ppiclf_cbind.f` |
| 2 | `IntegrateRK3` sets the loop bound `NPART*LRS` before `SetYdot`, which migrates particles | a particle arriving on a rank mid-step skips that RK stage (moved an extra `dt*u/3`) — multi-rank only | `0001-rk3-recount-particles-after-migration.patch` |
| 3 | `MapOverlapMesh` ships an element to a bin only if one of its GLL nodes lies in the bin | skewed/curved elements overlapping a bin with no node in it are missing; particles there are "not found" and get extrapolated values — silently | `0002-overlap-mesh-element-bbox.patch` (element bounding box, padded 1%) |
| 4 | Fluid fields are interpolated only at the first RK stage (`FinalizeInterp` resets the counter) | particle RK3 is first order in the fluid velocity seen along the path; for tracers it collapses to forward Euler | by design; fine for drag-dominated inertial particles, revisit for tracer-like particles |
| 5 | `ProjectParticleGrid` tests every particle against every GLL node of every element in its bin range | with one bin per rank, cost ~ particles × all local nodes (13 s/step for 10k particles, 216 N=5 elements) | `0003-projection-element-loop.patch`: skip elements whose bounding box is beyond the cutoff (bit-identical, 6× faster) |
| 6 | `ProjectParticleGrid` leaves the element loop (`exit`) at the first element whose lowest bin exceeds the particle's | assumes every element on a rank has a node in that rank's bin; false after 0002, so most elements were skipped (79 % of the force lost on 4 ranks) | `0003`: `cycle` instead of `exit` |
| 8 | `CreateBin` loops forever (`do while (bins_dx < d2chk)` with `n_bins` already 1) when a periodic direction of the domain is shorter than the filter cutoff | a thin periodic slab with a filter wider than its thickness hangs at start-up with no message | `0005-abort-on-short-periodic-length.patch`: abort with `Periodic length < cutoff, dir`; the ghost logic holds one periodic image, so the limit itself stays (keep every periodic length ≥ 2 x cutoff) |
| 7 | `CreateGhost` drops a ghost when one was already sent to the same rank, unless the new one is periodic | with periodic bins narrower than twice the cutoff a rank needs both the unshifted and the periodic image; the unshifted one was dropped (1e-4 of the projected force on 4 ranks) | `0004-ghost-periodic-images.patch`: deduplicate on (rank, image position) |
| 9 | `NearestNeighbor(i)` loops over every local particle and every ghost for each `i`, rejecting by sub-bin index; `InitSolve` rebuilds the overlap-mesh map and projects the particles on every RK stage of every substep | contact cost ~ N² per stage (a 5 000-parcel jet with 16 substeps: 48 N² pair tests per step) and 48 projections per step of which the fluid reads one | `0007-cell-list-neighbors-project-once.patch`: `SetNeighborBin` sorts particles and ghosts by a linear sub-bin key (heap sort, integer*8 keys) and `NearestNeighbor` visits the 27 cells by binary search; `ppiclf_lproj_step` (C: `ppiclc_solve_SetProjStep`) limits the overlap map and projection to the last RK stage of the substep the host marks, which `elibm` does for the last substep only. `elibm` also interpolates the (frozen) fluid velocity on the first and last substep instead of every one (`Config::interpEverySubstep` restores the old behaviour). Checks: `stokes_2d` exact on 1–3 ranks as before; `el_ibm_collision` with `interpEverySubstep` reproduces the unpatched run to 1e-7 (summation order), without it the body ends 1.5 % faster (bounces 3 vs 4 of 200; chaotic contacts, momentum budget −2.2e-3 vs −3.2e-3); particle work 87 → 12 s per 240 steps there and 509 → 72 s per 40 steps on the Pilobolus jet |

Verification, one-way (`rotation_tracer`, frozen solid-body rotation on the unit-sphere
`ethier.re2` mesh, N=7, 1000 tracers, one revolution in 600 steps):
positions match ppiclF's discrete (Euler-equivalent) solution to 2e-14 on
1, 2, 4 and 8 ranks with no particle lost; error against the exact rotation is
1.7e-2, the O(dt) of item 4. Before patches 0001/0002, multi-rank runs were off
by 1e-2.

Verification, two-way (`settling_twoway`, 10 000 particles, rho_p/rho_f = 100,
d_p = 0.01, Stokes time 0.056, mean phi_p = 5.2e-3, mass loading 0.52, fully
periodic unit box, 6^3 N=5 elements, Gaussian filter FWHM 0.15 truncated at
1e-4 of its peak, dt = 1e-3, 200 steps; 1 and 4 ranks agree to all printed
digits):

- projection: `int F_proj dV` vs `sum f_p` differs by 3.6–4.6e-4. A 3D Gaussian
  cut where it falls to 1e-4 of its peak loses `P(chi2_3 > 18.42) = 3.6e-4`
  of its mass, so this is the truncation plus GLL quadrature, nothing else.
- fluid budget: `P_f - int_0^t int FU dV dt` is -1.6e-3 of the gravity impulse
  at t = 0.2, the explicit extrapolation of `FU` inside nekRS (EXT2 telescopes
  to O(dt (F_n - F_0))).
- global momentum: `P_f + P_p - sum(m_p) g t` is -9.6e-4 of the gravity impulse
  at t = 0.2 (1/(1 - phi_p) and the explicit lag).
- physics: the whole periodic system accelerates at `a = m_p g / (m_p + m_f)
  = 0.344`, so drag tends to `m_p (g - a) = 0.344`; the run reaches 0.341 at
  3.6 Stokes times with slip velocity 0.036 = `v_t (1 - a/g)`.

The numbers above are with `qtl = 0`; with `qtl = 1` they change in the fifth
digit (mean `phi_p` is small and nearly uniform). The imposed divergence has
RMS 2.0e-4 at t = 0.2; the solved `div u` differs from it by 6.0e-5 RMS, the
same as nekRS's own pointwise divergence error without QTL in this run
(5.9e-5), so the constraint is enforced to the discretisation error. Dense,
strongly non-uniform `phi_p` is still untested.

Verification, EL–IBM (`el_ibm_collision`, fully periodic unit box, 8^3 N=5
elements, IBM sphere R = 0.15, rho_b/rho_f = 4, initially at rest; 200 EL
particles d_p = 0.01, rho_p = 2000 (Stokes time 1.1) fired at it at 0.5;
k_n = 500, e = 0.9, 10 particle sub-steps per fluid step dt = 5e-3, 240 steps;
1 and 4 ranks agree to the last printed digit but one):

- no EL particle enters the sphere: the closest centre stays at
  0.47 d_p or more from the surface (touching is 0.5 d_p);
- the sphere is pushed from u = 0.03 (carried by the flow the cloud drags
  along) to 0.27 while the cloud hits it between t = 0.15 and 0.35; the first
  particles rebound (up to 14 with u_x < 0), later ones only slow down since
  the sphere is already moving;
- total x momentum (fluid + EL + body excess) drifts by -0.3 % of the initial
  EL momentum by t = 1.2 (-1.0 % before the body contact impulse was made
  RK-weighted); -0.4 % of it builds up before any contact (the
  `1/(1 - phi_p)` factor in the dense cloud), the rest from the IBM coupling
  (lagged forces, the rigid internal-fluid model);
- IBM slip (RMS `|u_body - u|` at the markers) is 5e-3 at the end, under 2 %
  of the body speed, and peaks at 1.8e-2 during the impacts.

## 2b. Spray step 1: parcels and injection (`cases/spray_jet2d`)

Both paths treat an EL particle as a parcel of `N_p` droplets of diameter
`d_p`: the equation of motion is per droplet (drag + gravity, nothing else
is needed at `rho_l / rho_g ~ 1000`), the force on the fluid and the liquid
volume are per parcel. The ppiclF path stores the parcel liquid volume in
`rprop(JVOLP)` and derives `N_p` from it; the device path has a `np`
property. Parcels are created during the run (`Coupling::inject`) from a
deterministic generator shared by both cases, so the two runs see identical
input. No breakup, deformation or dense-regime drag yet.

Verification, quasi-2D slot jet: box 2 x 1 x 0.1 (40 x 20 x 1 elements,
N = 5; periodic x, z; free-slip y, so the x momentum of gas + parcels equals
the injected momentum exactly), gas `rho = 1`, `nu = 5e-4`, slot width 0.02
at x = 0.1, liquid `rho = 1000`, `d_p = 0.002` (tau_p = 0.44, Re_p0 = 4),
`u_jet = 1`, liquid volume fraction 0.01 in the slot (mass loading 10 at the
nozzle), 10 parcels per step of 2.4 droplets, dt = 2e-3, 1000 steps, no
gravity, 4 ranks:

| | ppiclF path | device path |
|---|---|---|
| single droplet vs drag ODE, max error / U0 | 7e-8 (RK3) | 7e-8 (SSP-RK3, see §4) |
| momentum budget at t = 2 (max over the run) | +8.6e-4 (2.8e-3) | +9.4e-4 (2.8e-3) |
| fluid budget `P_gas - int FU` | 1.6e-4 | 1.6e-4 |
| P_gas, P_parcels at t = 2 | 1.0720e-2, 2.9314e-2 | 1.0806e-2, 2.9232e-2 |
| centreline gas u_x, max | 0.8333 | 0.8336 |
| centreline difference | — | max 0.0055, rms 0.0013 |
| step time | 1.25 s (10 k parcels) | 0.19 s |

The two implementations (ppiclF's bins, ghosts and Gaussian sum vs `lpm_t`,
L2 projection and diffusion filter) agree to 0.8 % in momenta and 0.7 % in
the centreline velocity at the jet head, with the momentum budget closed to
1e-3 of the injected momentum in both. With lpm_t's RK2 and the end-of-step
force the device path gave 1.5e-5 on the droplet check and a centreline
difference of 0.0145; the RK-weighted force brought the `settling_gpu`
momentum drift from -5.6e-3 to -1.2e-3 of the gravity impulse (ppiclF path:
-1.0e-3). At dt = 5e-3 both runs blew up at
t = 0.5 when the induced gas velocity (0.83 u_jet) pushed the gas CFL past 1:
nekRS's own advection limit, not the coupling.

## 2b'. Plane laminar jet from parcels (`cases/jet_bickley`)

Open slab (inflow with a 5 % coflow, outflow, free-slip sides, 40 x 32 x 1
elements, N = 5, `nu = 5e-4`), a slot stream of small droplets
(`tau_p = 0.016`) that stop within ~0.16 of the nozzle, so far downstream
the gas must be the Bickley plane laminar jet of the injected kinematic
momentum flux J = 0.02:
`u_c = 0.4543 (J^2/(nu x))^(1/3)`, `u = u_c sech^2(0.2752 (J/(nu^2 x^2))^(1/3) y)`.
The nekRS-only reference is the same J as a fixed Gaussian body force
(`source_only = 1`). Both run to t = 20 (steady).

Body force: `int u (u - u_co) dy` is constant along the jet to 0.3 % at
0.0173, 14 % below J because the free-slip sides confine the entrainment
(the coflow outside the jet is slowed, the excess velocity goes negative at
|eta| > 2 and that deficit is in the integral). Against Bickley with the
measured 0.0173: centreline decay within 3.7 %, half-width within 12 % and the
profile is sech^2 — the plane-jet similarity is reproduced; the 14 % is the
domain, not the solver.

First parcel attempt (u_jet = 1, mass loading 10): the gas carried only
0.0105 and the parcels the rest. Not an error: once the droplets have
decelerated to the gas speed (~0.5 u_jet) they still carry their mass flux
times that speed, half of J at this loading. The test therefore needs the
liquid *mass* flux to be small while J is kept: u_jet = 10, mass loading
0.01 (parcels keep 0.5 % of J). The stopping stream is a stronger, more
concentrated force than the Gaussian blob (J / (w u_jet tau_p) against
J / (2 pi sigma^2)), so the slot was widened to 0.04 and the gas still
peaked at 0.76 u_jet-independent units and crossed nekRS's CFL limit at
dt = 5e-3; the parcel runs use dt = 2.5e-3.

Parcel run (u_jet = 10, w = 0.04, phi_inj = 5e-6, 10 parcels per step, 8000
steps to t = 20, 11 700 parcels in the domain at the end), window
0.9 < x < 1.8:

| | parcels | body force |
|---|---|---|
| `int u (u - u_co) dy` over the window (set J = 0.02) | 0.0169, constant to 0.3 % | 0.0173, constant to 0.3 % |
| J from the u_c decay (`u_c^-3` linear in x) | 0.0168 | 0.0165 |
| virtual origin x0 | 0.572 (nozzle 0.5 + stopping length) | 0.325 |
| u_c vs Bickley at the measured J, max rel. err | 3.5 % | 3.7 % |
| half-width vs Bickley, max rel. err | 13 % | 12 % |
| profile at x = 1.2 | sech^2 (figure) | sech^2 |

The parcel jet carries 2.3 % less than the body-force jet (0.5 % stays with
the parcels, the rest is the slightly different near field); both reproduce
the x^-1/3 centreline decay, the sech^2 profile and a momentum flux that is
constant along the jet. The half-width error of both against Bickley is the
coflow/confinement (the excess velocity is negative outside the jet, which
narrows the half-width definition), not the particle coupling: the two
runs differ from each other by 6 % in b.

Step-2 sensitivity (same case to t = 15, window 0.9 < x < 1.8, J measured
at 0.0173 as above):

| run | J(x) mean | J from u_c decay | x0 | u_c vs Bickley | half-width vs Bickley |
|---|---|---|---|---|---|
| base: filter 0.04, 10 parcels/step | 0.0169 | 0.0168 | 0.572 | 3.5 % | 13.4 % |
| filter 0.06 | 0.0169 | 0.0166 | 0.511 | 4.2 % | 15.3 % |
| 40 parcels/step (47 000 parcels) | 0.0169 | 0.0169 | 0.563 | 2.5 % | 13.4 % |

The far-field jet does not depend on the filter width or the parcel count:
the momentum flux is identical to three digits and the decay constants agree
within 1–2 %; the filter only moves the virtual origin (a wider filter spreads
the source, x0 0.57 → 0.51). Filter width 0.03 at dt = 2.5e-3 crossed the
CFL limit (a narrower filter makes the stopping stream a stronger local
force); it needs dt = 1.25e-3 and was not run. A dt check was not run
either, beyond the two dt that bracket the CFL limit.

## 2b''. Droplet-driven jet vs a water jet (`cases/spray_jet_water`)

Question: how close does a gas jet driven by water-like droplets come to a
water jet? Quasi-2D slab 0 < x < 3, |y| < 0.8 (free-slip sides), z 0.1
periodic, 1920 elements N = 5, ν = 5e-4, coflow u_co through the inflow
plane, outflow at x = 3. Droplets: ρ_p/ρ_f = 833, d = 2e-3 (Stokes stopping
length ≈ 40 slot widths, as a 100 µm water drop at 10 m/s from a 2 mm slot),
injected at x = 0.5 from a slot w = 0.04 at u_jet = 10 with liquid volume
fraction φ in the stream, i.e. kinematic momentum flux J = (ρ_p/ρ_f) φ u_jet²
w. Sweep φ = 5e-6, 5e-5, 5e-4 (J 0.017, 0.17, 1.7; liquid/gas mass flux
0.004, 0.04, 0.42). References, same mesh: (i) `inlet_jet = 1`, the same J as
a top-hat velocity inlet of width w on x = 0, no droplets; (ii) Bickley with
x0 and J fitted to (i); (iii) the liquid jet, u = u_jet, all momentum in the
liquid, half-width w/2. Fields are time averages (`t_avg`); the droplet
velocity is the parcel mean in x bins and the liquid momentum flux J_l =
(ρ_p/ρ_f) φ u_jet w ⟨u_d⟩ (mass flux conserved). `sweep.sh`,
`scripts/spray_jet_water.py`.

| φ | u_co | u_d at x = 2 (u_jet 10) | liquid J at outflow | gas u_c / inlet jet u_c at x = 2 | min u (backflow) |
|---|---|---|---|---|---|
| 5e-6 | 0.05 | 1.9 | 4 % | 1.57 | 0.005 |
| 5e-5 | 0.11 | 2.5 | 8 % | 0.49 | −0.48 |
| 5e-4 | 0.25 | 4.1 | 23 % | 0.55 | −1.6 (inlet jet too) |

Findings. Dilute: the droplets give the gas 96 % of their momentum inside
the box, so the result is a spray-induced gas jet, not a water jet; because
the momentum is deposited along the path the induced jet is narrower than
the inlet jet (half-width 0.03–0.08 vs 0.05–0.18) and faster on the
centreline beyond x ≈ 1.3, while the inlet jet follows Bickley within 4 %.
Dense: the droplets keep 0.41 u_jet at x = 2 and 0.23 at the outflow, the
liquid holds 23 % of J at the outflow and the gas jet stays about the slot
width, i.e. "liquid core plus a thin gas sheath", but the gas carries more
than half of J from x ≈ 1.5 on. How water-jet-like the droplet jet is is set
by (1) whether the distance of interest is shorter than the droplet stopping
length and (2) the loading; with this d only x < 1 (12 slot widths) behaves
as a water jet, and the liquid core itself is outside the EL model.

Caveats. The droplet jet adds momentum without gas, so the coflow must
supply its entrainment: at u_co = 0.05 the φ = 5e-5 case reversed the outer
flow to −0.7 and its gas momentum flux read 111 % of J (backflow squared and
the pressure term), hence u_co ∝ J^(1/3). At J = 1.7 even the inlet jet
(Re_slot 516, unsteady) recirculates in the 1.6-wide box, Bickley is not
drawn, and the average (t 3–5) is short and asymmetric; a wider box and a
longer average need the GPU (0.15 s/step on 4 MI300A, 0.6 on 4 CPU ranks).
The dense case needs dt = 2e-4 with `advectionSubCyclingSteps = 2` (CFL
abort at 5e-4 without subcycling). The device path has no restart: the
parcel state is not checkpointed, so a run that overruns its allocation
leaves no fields.

## 2c. Round particle-laden jet (`cases/jet_modarress`, prepared)

The standard experiment for two-way EL codes with solid particles: Modarress,
Tan & Elghobashi (1984), air jet, D = 20 mm, Re_D = 13 300, 50 um glass
beads (rho_p/rho_g = 2490, St = tau_p U_0/D = 11.5), mass loading 0.32 and
0.85; centreline gas and particle velocity decay and radial profiles. The
case is set up in nondimensional form (D = U_0 = rho_g = 1): box 20D x 8D
x 8D, 40 x 24 x 24 elements at N = 5 (10^6 points, a coarse LES grid),
smoothed top-hat nozzle inflow with a 3 % coflow, outflow, symmetry sides,
parcels over the nozzle disc at the gas speed. It is turbulent, so it is a
GPU-node job (hours), and on this laptop the full mesh does not even link
(Nek5000's static arrays exceed the macOS arm64 linker's 2 GB range at any
rank count). A 16 x 10 x 10 copy (`jet_coarse.re2`) ran 20 steps on 4 CPU
ranks (0.7 s/step) as a smoke test: injection, coupling and the report are
exercised, nothing physical is claimed. The experimental curves still have to
be digitised from the paper (or from Apte, Mahesh & Lundgren 2003, who
simulated it) into `scripts/`.

## 3. Known limitations

- No IBM–IBM contact and no wall contact; ppiclF's wall support
  (`InitWall`) is wrapped but not used by the EL + IBM model.
- Gravity acts on EL particles without buoyancy (heavy-particle limit).
- One Gaussian width serves both EL projection and IBM spreading (ppiclF has
  a single filter), so it must suit both: wider than the GLL spacing and
  narrow enough for the IBM interface.
- Bodies are replicated on every rank; fine for tens of bodies, not for
  thousands.
- The body contact impulse is the RK-weighted integral of the force the EL
  particle received (`ppiclc_elibm_BeginStep`, `rprop(JI*)`), so EL–body
  momentum exchange is now consistent with the particle update; the body
  itself is still advanced with forward Euler.

## 4. EL particles on the GPU (`src/elgpu.hpp`, prototype)

### What nekRS already provides

`lpm_t` keeps the particle state on the device and does findpts, interpolation,
RK/AB integration and migration (host crystal router). After `migrate()` every
particle lives on the rank owning its element and `interpolator().data()`
holds that element and the reference coordinates in particle order on the
host — exactly what a projection kernel needs, and two small arrays to copy.

### What was added (`src/elgpu.okl`)

- `elgpuRHS`: Schiller–Naumann drag + gravity as the `lpm_t` user RHS.
- `elgpuForce`: the force on the fluid and the particle volume per particle,
  from the *current* fluid velocity at the new positions
  (`pointInterpolation_t::eval`; `lpm_t::interpolate()` would use the state
  extrapolated to the last RK stage).
- `elgpuDeposit`: transpose interpolation, `acc_n += q_p l_j(r) l_k(s) l_l(t)`
  over the nodes of the particle's element (`@atomic`), then `oogs` gather-
  scatter and division by the assembled mass matrix: the L2 projection of the
  point sources, conservative to round-off (`proj` = 5e-16 in
  `settling_gpu`). No ghost particles are needed: the projection is assembled
  across elements by the gather-scatter.
- Gaussian filter as explicit diffusion to pseudo-time `sigma^2 / 2` with
  `L f = invM dssum(K f)`, `K` the SEM stiffness matrix of nekRS's elliptic
  solvers (`core-weakLaplacianHex3D`); the weak form integrates to zero, so
  the filter conserves. The step is set from the spectral radius of `L`,
  measured once by power iteration (4.2e4 on the 6^3 N=5 box: 57 steps of
  3.6e-5 per field), and the sign from the Rayleigh quotient. Two things
  found on the way: `opSEM::laplacian` wraps this kernel but is unused in
  nekRS and passes an uninitialised field-offset table to it (segfault), and
  the obvious substitute, the weak divergence of the dssum-averaged strong
  gradient, has a spectral radius 3x smaller and leaves element-interface
  kinks in `phi_p` that the pressure solver cannot follow (divergence error
  8e-4 instead of 2e-5).
- The QTL divergence takes `d phi_f/dt = +div(phi_p v_p)` from the projected
  particle volume flux (deposited and filtered like the other fields) rather
  than a finite difference in time: the L2 projection's slope is
  discontinuous when a particle crosses an element face, and the finite
  difference turned that into node-scale noise (imposed divergence 6x too
  large). `Config::qtlFromFlux = false` keeps the finite difference.
- `elgpuSource`: `FU = F / (1 - phi_p)` and the QTL divergence on the device.
- Periodic wrap kernel; particles leaving a non-periodic domain are deleted.

### nekRS `lpm_t` finding

`lpm_t::integrateRK3` and `integrateRK4` (nekRS v26, `src/core/plugins/lpm.cpp`)
pass the start-of-step state `o_y_` to the user RHS at the intermediate
stages instead of the stage state `o_ytmp_` (the positions for the fluid
interpolation *are* the stage positions, only the state handed to the RHS is
stale). For a velocity-dependent RHS the scheme is then first order: in the
single-droplet check of `spray_jet2d` the velocity error was 1.9e-3 U0 with
"RK3" and 1.5e-5 U0 with RK2, which is implemented correctly.
`patches/nekRS/0001-lpm-rk-stage-state.patch` is the upstream fix (not
applied to the submodule or the installed nekRS). `elgpu` does not depend on
it: it integrates with its own SSP-RK3 through `lpm_t::setUserODESolver`
(`Coupling::ssprk3`, stage positions handed to the interpolator), which gives
7e-8 U0 on the same check, and accumulates the force on the fluid with the
same stage weights (prop `fAcc`, migrates with the parcel), so the fluid
receives what the parcels lose. `Config::rkOrder = 1, 2` fall back to
lpm_t's own integrators with the end-of-step force.

### Second `lpm_t` finding: variable numbering

`addVariable` / `addProp` store `dofIds[name] = dofIds.size()` (the variable's
position in the list) while `getDOF` / `getProp` slice at `id * fieldOffset`
(a field index). The two agree only while every earlier variable has one
component, so a variable registered after a multi-component one is laid over
the wrong fields: a 2-component "tab" registered after the 3-component
"velocity" landed on velocity's y and z. `patches/nekRS/0002-lpm-dof-field-
index.patch` makes the id the first-field index. This repo works around it by
registering single-component variables first and the one multi-component
variable (velocity, fAcc) last.

### TAB droplet deformation and breakup (`cases/tab_breakup`)

`Config::tab` adds the TAB distortion y and its rate as particle DOFs
(O'Rourke & Amsden 1987: CF = 1/3, CB = 1/2, CK = 8, CD = 5), integrated
with the particle SSP-RK3, the dynamic drag `C_d (1 + 2.632 y)` of Liu,
Mather & Reitz, and in-place breakup when y > 1: the parcel becomes
`N_p (r/r_32)^3` droplets of the Sauter radius from the TAB energy balance,
y is reset, the liquid volume kept, no velocity kick. Verification on
droplets released into quiescent gas at We = 10–300 (`d = 0.002`,
`sigma = 1e-4`, `rho_l = 1000`, `mu_l = 1e-3`, one-way):

- the first three steps of y, y' and v match an independent Python SSP-RK3
  of the same ODE to 6 digits;
- the We = 10 droplet oscillates with period 0.224/0.222/0.224 against the
  analytic damped period 0.2230, about `y_eq = We/24`, first peak 1.61 y_eq
  (damped analytic 1.76; We decays through the drag);
- no breakup at We = 10, 12, 15 (TAB's critical We is 12 for an undamped
  droplet; liquid damping, Oh = 0.07, moves it above 15); breakup at We ≥ 18
  with `T = t_b U sqrt(rho_g/rho_l)/d` = 1.17, 1.06, 1.00, 1.00, 0.95, 0.93 for
  We = 18, 25, 35, 50, 80, 120 against the Pilch & Erdman (1987) *initiation*
  time `1.9 (We-12)^-1/4` = 1.21, 1.00, 0.87, 0.77, 0.66, 0.59: TAB's y = 1
  event is the onset of breakup and sits on that curve at low We, 1.6x above
  it at We = 120 (TAB saturates where the correlation keeps falling); the
  *total* breakup time is 4–5x longer, as expected;
- child size `d_32/d` = 0.40 (We = 18) to 0.10 (We = 120).
- The We = 200 and 300 droplets broke repeatedly within a few steps and
  were lost: each breakup leaves children whose own We is still above 12,
  and after three cascades `tau_p` of the children falls below dt, the
  explicit drag goes unstable and the parcel is deleted as unfound. After
  breakup dt must resolve the children's response time, or the drag needs
  an implicit (exponential) update — not done yet.

### Not there yet

Particle–particle contact (needs a device cell list: counting sort by cell,
then a neighbour loop; ghosts across ranks only for particles within the
contact distance of a rank's element boundary), IBM markers (the same deposit
kernel spreads marker forces; the body reduction is a segmented sum over
marker ids), and walls. The Gaussian filter would be cheaper as one implicit
Helmholtz solve with nekRS's elliptic solver than as ~60 explicit steps per
field (7 fields).

### Verification (`settling_gpu`)

The `settling_twoway` case on the device path (same box, particles, filter
width and `qtl`), 200 steps, 1 and 4 ranks identical to all printed digits.
Against the ppiclF path at t = 0.2: fluid momentum -5.666e-2 vs -5.631e-2
(0.6 %), particle momentum -4.865e-2 vs -4.851e-2 (0.3 %), drag sum -0.3417
vs -0.3410 (0.2 %); imposed divergence RMS 1.98e-4 vs 2.01e-4 and the
solver's divergence error 5.9e-5 vs 6.0e-5. Projection conservation is
round-off (3e-16) instead of the Gaussian truncation (4.6e-4). The global
momentum drift is -1.2e-3 of the gravity impulse (ppiclF path: -1.0e-3) with
the RK-weighted force on the fluid; with the end-of-step force it was -5.6e-3.

### Where the time goes

With ppiclF on the CPU the particle side is 87–97 % of the step
(`udfExecuteStep` in `settling_twoway` and `el_ibm_collision`). The
`lpm_t` path moves everything but migration and the two index arrays onto the
device; with OCCA's serial backend it is already 8–10x faster per step than
ppiclF for the same case (0.24 s vs 2.0 s on 1 rank, 0.09 s vs 0.9 s on 4),
and nothing in it is host-bound on a GPU except the migration. Only the CPU
backend has been run so far; the kernels use nothing beyond `@atomic`, which
nekRS reports as supported on the device.

## 5. Validation against the original ppiclF and NekIBM

(`validation.md` collects every check in the repo, these included, in a
uniform set-up / reference / result / interpretation form.)

Three checks that the merged code reproduces the codes it was built from:
the ppiclF library itself before and after `patches/ppiclF`, the ppiclF
two-way coupling against ppiclF's own host (Nek5000), and the IBM against
NekIBM. Scripts and inputs: `scripts/ppiclf_regression.py`,
`cases/settling_twoway/nek5000_reference`, `cases/ibm_fixed_sphere`;
figure: `scripts/plot_validation.py` → `docs/img/validation.png`.

![validation against the originals](img/validation.png)

### 5a. ppiclF library, pristine vs patched (ppiclF's own examples)

Both libraries built the same way (gfortran, no `-DPPICLC`) and run on
ppiclF's `examples/stokes_2d` (250 particles per rank, Stokes drag,
tau_p = 1/9.8, from rest, dt = 1e-4, 10 000 steps) on 1, 2 and 3 ranks, and
on ppiclF's `tests/test1` (interpolation and projection diagnostics).
`stokes_2d` has an exact solution, v = -g tau (1 - e^{-t/tau}), so every
particle is checked (the VTU `TIME` tag is the start of the step; the state
in the file is one dt later).

| library | ranks | max error in v | max error in displacement | particles off |
|---|---|---|---|---|
| pristine | 1 | 3.7e-8 | 3.4e-8 | 0 |
| pristine | 2, 3 | 1.8e-3 | 1.7e-3 | 1 of 500 / 750 |
| patched | 1, 2, 3 | 3.7e-8 | 3.4e-8 | 0 |

The pristine library is exact on one rank and loses one particle's RK3
stage after a bin migration on 2 and 3 ranks (patch 0001, documented in
section 2); the patched library is exact on every rank count. `test1`
prints identical diagnostics for both libraries on 1–3 ranks (TimeI error
9.3e-9, Prjct error 1.3e-8), i.e. patches 0002–0005 change nothing on
inputs they are not triggered by.

### 5b. Two-way coupling: nekRS + ppiclF vs Nek5000 + original ppiclF

`cases/settling_twoway/nek5000_reference` runs the settling box on Nek5000
v19 with the unpatched ppiclF and its Nek5000 example wiring (momentum
source F / (1 - phi_p) / rho from `GetProFldIJKEF`, interpolation and
`IntegrateParticle` in `userchk`), BDF2, same mesh, dt, filter and
particle population (different random positions). Budget at the same times
(4 ranks each; P_f fluid momentum, P_p particle momentum, sum f total drag):

| t | code | P_f | P_p | sum f |
|---|---|---|---|---|
| 0.04 | Nek5000 + ppiclF | -5.682e-3 | -1.583e-2 | -0.2306 |
| 0.04 | nekRS + ppiclF (this repo) | -5.333e-3 | -1.552e-2 | -0.2283 |
| 0.12 | Nek5000 + ppiclF | -2.974e-2 | -3.389e-2 | -0.3297 |
| 0.12 | nekRS + ppiclF (this repo) | -2.919e-2 | -3.362e-2 | -0.3300 |
| 0.20 | Nek5000 + ppiclF | -5.696e-2 | -4.883e-2 | -0.3404 |
| 0.20 | nekRS + ppiclF (this repo) | -5.631e-2 | -4.851e-2 | -0.3410 |

At t = 0.2 the two codes agree to 1.2 % in fluid momentum, 0.7 % in
particle momentum and 0.2 % in total drag; the early-time differences are
larger (6 % in P_f at t = 0.04, when P_f is itself small) and come from the
different time integrators (BDF2 in Nek5000 against BDF3/EXT in nekRS,
with the source extrapolated as described in section 1) and the different
random positions. The device path (`settling_gpu`) sits within the same
band (section 4). Nek5000's own momentum budget closes to 1 % of the
gravity impulse (`total` column), nekRS's to 0.1 %.

### 5c. IBM: fixed sphere drag at Re = 10 (`cases/ibm_fixed_sphere`)

NekIBM's `IBM_test/simple` is a fixed sphere (d = 0.01, u_in = 1, nu = 1e-3,
Re = 10) in a 4d x 4d x 4d box, periodic laterally, inflow/outflow in y.
`cases/ibm_fixed_sphere` is the same set-up on this repo's IBM
(`elibm::Body` with the new `fixed` flag, 1963 markers at 4e-4 spacing,
Gaussian FWHM 8e-4, 20^3 elements, N = 5, dt = 2.5e-4, 200 steps). The
reported drag coefficient C_d = F_y / (rho u^2 pi d^2 / 8) from the total
marker force:

| step | t | C_d |
|---|---|---|
| 5 | 0.00125 | 11.89 |
| 20 | 0.005 | 6.11 |
| 50 | 0.0125 | 4.89 |
| 100 | 0.025 | 4.73 |
| 200 | 0.05 | 4.694 |

Reference values for an unbounded sphere at Re = 10: Schiller–Naumann
4.15, Clift–Grace–Weber standard drag 4.3. The 4d box is not unbounded: the
sphere sits 2d from the inflow plane and in a laterally periodic array of
spacing 4d (volume fraction 0.8 %), for which the Stokes-limit array
correction (Sangani–Acrivos) is a factor 1.5 and the finite-Re correction
is smaller. The 9–13 % excess over the unbounded correlations is therefore
the blockage of NekIBM's test box, not an IBM error; the marker slip
(mean |u - U_body| over the markers, 18 % of u_in) is the diffuse-interface
velocity left on a one-cell-wide Gaussian interface and is the same
quantity NekIBM reports as its interface error. Lateral forces are 1e-10,
as the symmetry demands.

Running NekIBM itself on this machine did not work: the author's build
targets Intel compilers on a cluster (`lelg` 72 000, `lpmin` 8). With
gfortran 16 on macOS arm64 it builds (`-std=legacy
-fallow-argument-mismatch`, `lpmin` 8, short `SESSION.NAME`) but the
author's `simple` mesh fails Nek's Jacobian check and a regenerated 10^3
mesh segfaults in Nek's dealiasing interpolation
(`set_dealias_rx` → `intp_rstd` → `mxm`) on the first step, after the IBM
initialisation has completed and printed its volume-fraction check; the
crash is in the Nek5000 v17 core, not in the IBM routines, and persists at
`-O0` and with a 512 MB main stack. The direct NekIBM-vs-this-repo drag
comparison therefore still needs a Linux/Intel node; the recipe above is
what to run there (`IBM_test/simple`, `QP*.dat` column `jf0`).

### 5d. IBM against NekIBM's own reference data

NekIBM's paper (Yang & Balachandar, J. Supercomput. 77, 2897, 2021) is
behind a paywall and its figures could not be read; its reference list and
`IBM_test` inputs show what it validated against: Johnson & Patel (1999) for
the fixed sphere, Mordant & Pinton (2000) for a settling sphere, and the
Richardson–Zaki / Yin–Koch correlations for clouds. The two single-sphere
references were run on this repo's IBM with NekIBM's own inputs
(`cases/ibm_sphere_re100`, `cases/ibm_settling_sphere`, refinements in
`*_fine`), at the resolution a laptop allows (NekIBM's Set1sphere mesh has
79 380 elements at N = 7); figure `scripts/settling_reference.py` →
`docs/img/nekibm_refs.png`.

![NekIBM reference cases](img/nekibm_refs.png)

Midplane velocity magnitude of the same runs at their last step
(`src/fieldDump.hpp` writes `plane_z0.csv`, `scripts/plot_slices.py` plots
it; red circle = nominal sphere). With the 0.08 d Gaussian the stagnant
region at Re 10 extends well outside the circle, with 0.04 d it hugs it;
at Re 100 the standing eddy behind the sphere is about one diameter long
(Johnson & Patel: 0.87 d); the settling sphere is shown in its own frame
with the wake behind it.

![midplane slices](img/ibm_slices.png)

| case | NekIBM input | reference | this repo | notes |
|---|---|---|---|---|
| settling glass sphere, Ga 49.1, rho_p/rho_f 2.56 | `Set1sphere` (nu 0.005416, d 1/6, g 9.81, 1.2 x 1.2 cross-section periodic) | Mordant & Pinton: Re_t = 41, u_t = 1.332 | u = 1.249 at t = 1 (N = 7, FWHM 0.12 d, laptop), 1.244 (N = 8, FWHM 0.10 d); on NekIBM's mesh (`hires`: 21 x 180 x 21, N = 7, markers d/20, 60 d column, Tuolumne 16 MI300A) u = 1.273 at t = 1 and 1.299 at t = 1.2 (Re 40.0), still rising slowly | −6 % → −2.5 % with resolution; filter-insensitive (0.4 %); the 7.2 d lateral period (same in `hires`) hinders settling by up to 14 % in the Stokes limit (Hasimoto, phi^(1/3) = 0.083), less at Re 41; standard-drag ODE gives 1.427 (Re 44), 7 % above the measurement |
| fixed sphere, Re 100 | `fixsphere/Re100` box (8d x 15d x 8d, inflow/outflow in y, periodic x, z) | Johnson & Patel: C_d = 1.09, standing eddy 0.87 d | C_d = 1.286 at U t/d = 10 (N = 5, FWHM 0.12 d, 16 x 30 x 16 elements, laptop), eddy 1.00 d; C_d = 1.201, eddy 0.95 d on NekIBM's mesh (`hires`: 32 x 60 x 32, N = 7, FWHM 0.04 d, Tuolumne, 8 MI300A) | +18 % → +10 % with the sharper interface (marker slip 3.9 % → 2.8 %); C_d still falling by 0.002 per d/U at U t/d = 10, so part of the rest is the developing wake |
| fixed sphere, Re 10 | `simple` box (4d)^3 | standard drag 4.15–4.3 | C_d = 4.69 with FWHM 0.08 d (two GLL spacings, marker slip 18 %), 4.09 with FWHM 0.04 d (one spacing, slip 31 %) | the two widths bracket the reference: a wide Gaussian enlarges the body, a one-cell one under-enforces no-slip; converging needs a finer grid, not a narrower filter |

What this shows: with NekIBM's own set-ups the IBM reproduces the reference
drag and settling velocity to 6–18 % on the laptop grids, with the sign and
size expected from the Gaussian interface width at d/10 resolution (fixed
spheres) and from the periodic-array hindrance of NekIBM's narrow column
(settling). On NekIBM's own meshes (section 6, Tuolumne) the Re 100 drag
error halves to +10 % and the standing eddy shortens from 1.00 d to 0.95 d
(reference 0.87 d), and the settling sphere comes within 2.5 % of the
measured terminal velocity (1.299 at t = 1.2, still rising, against
1.332), i.e. the interface width is the leading error and the scheme
converges towards the references as it is refined; the remaining
offset at U t/d = 10 includes a still-developing wake (Johnson & Patel's
value is the steady state). The paper's numbers were not available, so the
comparison is to the experiments and correlations NekIBM itself used.

Practical findings on the way: nekRS's mesh repair (`xyz repair`) diverges
and the Jacobian check aborts when a case's `.re2`/`.usr` are symlinks, and
on these periodic genbox meshes some 8-rank partitions failed the same way
where 4 ranks pass; a Re 100 run at N = 6 with dt = 2.5e-4 reached CFL > 1
on the element-edge GLL spacing and blew up at step 120 (dt = 2e-4 at N = 5
is stable); the nek interface data must stay under 2 GB per rank on macOS
arm64 (lelt x lx1^3 below about 6.5e5).

## 6. Running on Tuolumne (LLNL, MI300A, flux)

nekRS has no official recipe for Tuolumne; the Frontier `PrgEnv-gnu` one
(nekRS_HPCsupport) works with the gfx942 target. The ppiclF build script uses
gfortran flags and the UDF links `libgfortran`, so everything is built with
the GNU programming environment:

```bash
# no cpe/25.03: mixing it with the system default cray-mpich links libmpifort 9.x against libmpi 8.x
module reset && module load PrgEnv-gnu gcc-native craype-accel-amd-gfx942 \
  rocm/6.3.1 cmake python/3.12.2 && module unload cray-libsci
export NEKRS_HOME=/p/lustre5/<user>/nekrs-install
cd external/nekRS && CC=cc CXX=CC FC=ftn ./build.sh -DCMAKE_INSTALL_PREFIX=$NEKRS_HOME \
  -DENABLE_HYPRE_GPU=off -DENABLE_ADIOS=off -DOCCA_ENABLE_CUDA=off -DOCCA_ENABLE_DPCPP=off  # ADIOS links the python module's old libzmq
# cases (ppiclF with the Cray wrappers, one rank per GPU)
export FC=ftn CC=cc LAUNCHER="flux run -g 1 -n"   # this flux takes -g, not --gpus-per-task
flux alloc -q pdebug -N 1 -B <bank> -t 60m
scripts/run_case.sh cases/ibm_fixed_sphere sphere 4 --backend HIP --device-id 0  # flux shows one GPU per task
# batch (from the repo root; flux copies the script to /var/tmp, so it finds the repo through $PWD)
flux batch -q pbatch -N 1 -B <bank> -t 3h -n 4 -g 1 --output=build/x.out scripts/tuolumne_batch.sh <case dir> <casename> 4
```

Measured on one node (4 MI300A): `ibm_fixed_sphere` 0.27 s/step (11x the
laptop, C_d bit-identical to the laptop run), `ibm_sphere_re100/hires`
1.9 s/step on 4 GPUs and 1.1 s/step on 8 (two nodes; the host-staged ppiclF
side dominates at 21M points). `pbatch` carried a backlog of several
thousand jobs, so the Re 100 hires run went through `pdebug` on two nodes
(2000 steps in 41 min, `cases/ibm_sphere_re100/hires/tuolumne_8gpu.log`, the
`sphere:` history plus every 50th step time); the settling hires case waits
in `pbatch` via `scripts/tuolumne_batch.sh`; it was finally run in `pdebug` on
4 nodes (16 GPUs, 2.5 s/step: 1.7x faster than 8 GPUs; 32 ranks segfaulted
in the set-up, not pursued) for 1207 steps to t = 1.2
(`cases/ibm_settling_sphere/hires/tuolumne_16gpu.log`). ppiclF is pre-built on a login
node (gslib download) into `build/<case path with / as _>`; `| head` on a
running job's output file closes the pipe and kills the job.

NekIBM-resolution inputs for the section 5d comparison are in
`cases/ibm_sphere_re100/hires` (32 x 60 x 32 elements, N = 7, 21M points,
markers d/50, FWHM 0.04 d) and `cases/ibm_settling_sphere/hires`
(21 x 180 x 21 elements on the 60 d column, N = 7, 28M points, markers d/20
as NekIBM's `n_dh = 20`, FWHM 0.1 d). The `.re2` meshes are committed
(13 and 17 MB) because genbox is not available there.

## 7. Pilobolus sporangium launch (preparation)

Target: the discharge of a *Pilobolus kleinii* sporangium (Yafetto et al.
2008, PLoS ONE 3:e3237): a 350 µm sporangium is pushed off the vesicle by a
sap jet to ~9 m/s within 0.2 ms, then decelerates at ~1300 m/s² during
0.3–1.2 ms of flight, 7–9x what an equivalent sphere's drag gives, while
the sap spreads into a disc around it and a tail that breaks into ~100 µm
drops. Re ≈ 200. The five steps of the hand-off, in order; each has its
check.

### 7.1 Separate EL and IBM filter widths

ppiclF has one Gaussian filter, and its width sets the ghost-exchange and
truncation distances. The EL projection (force, φ_p) wants a width of a
few particle spacings; the IBM spreading wants one to two grid spacings.
Patch `0006-per-particle-gaussian-width` gives every ppiclF particle its
own FWHM in an rprop slot (`PPICLF_R_JFILT`, registered through the new
`ppiclf_solve_InitParticleFilter(jfilt)`): the projection loop uses that
particle's σ for both the exponent and the normalisation (real and ghost
particles, grid and sub-bin projections), and the global filter is set to
the larger of the two widths so every neighbour is still reached. A
per-particle width wider than the global one aborts. `Config::filterWidthIbm`
(0: same as `filterWidth`) is what the markers get; EL particles get
`filterWidth`, including injected parcels; the body-stability check and the
marker thickness use the IBM width.

Checks: with equal widths `el_ibm_collision` reproduces its previous result
to all printed digits but the last of the slip (4.843e-3 → 4.844e-3) and
`ibm_sphere_re100` bit for bit (C_d 1.2860). With EL 0.06 and IBM 0.03
(`filter_width_ibm` in the collision par) the run is stable (the body
threshold ρ_b/ρ_f > 1.64 instead of 2.28), the marker slip halves
(4.8e-3 → 6.7e-3 of the body speed at the end, 2.0e-2 → 1.2e-2 during the
impact), the sphere ends at u = 0.2718 instead of 0.2710, and the global
momentum closes to −4.5e-3 of P_0 against −3.2e-3 with equal widths: the
same explicit-lag loss, slightly larger because the narrower shell reacts
faster at the contact.

### 7.2 Prescribed-motion bodies

`Body::prescribed`: the UDF sets x, v (and w) for the new time before
`step()`; the coupling pushes that state to ppiclF before the particle
sub-steps so the markers force the fluid to the new velocity, skips the
dynamics for that body (periodic wrap only) and still reports the marker
force sum in `hydroForceOnBodies()`. For an accelerating body the force on
the body proper is that sum plus ρ_f V dU/dt, the inertia of the fluid
inside the shell (Uhlmann); the Pilobolus UDF adds it.

Check (`cases/ibm_sphere_moving`): the `ibm_sphere_re100` box made fully
periodic, fluid at rest, the sphere driven at −u_in in y from y = +5d. In
the body frame that is the fixed sphere in a stream. Over U t/d = 8–10 the
moving sphere gives C_d = 1.257 ± 0.029 (mean ± std over 11 reports) against
1.289 for the fixed sphere on the same grid, i.e. 2.4 % lower with a
±2 % step-to-step oscillation the fixed case does not have: the markers of
a moving body cross GLL cells, and the explicit direct forcing samples the
grid velocity at new relative positions every step. The oscillation
averages out; a finer grid or a wider IBM Gaussian reduces it. The
periodic 15d column also lets the sphere approach its own start-up
disturbance after 10d of travel (the last report drops 5 %), so the
comparison window is U t/d < 10. The run itself was slow (25 s/step on the
laptop against 2.5 s/step fixed, with one step of 2000 s): the machine
slept during the run; the moving-body cost on Tuolumne (settling sphere,
4.2 s/step on 8 GPUs against 1.1 s/step fixed) is a separate, real item.

### 7.3 Fixed sphere at Re 300 (prepared, needs Tuolumne)

`cases/ibm_sphere_re300`: the Re 100 hires mesh and interface (32 x 60 x 32,
N = 7, markers d/50, FWHM 0.04 d), ν = 1/300. Johnson & Patel (1999):
C_d = 0.656 (time mean), St = f d/U = 0.137 (hairpin shedding, period
U t/d = 7.3). The wake needs U t/d ≈ 50 to settle and ~5 periods to
measure St, so 20 000 steps at dt = 5e-5: `numSteps = 5000` chunks with
`startFrom`, 1.1 s/step on 8 MI300A → 1.5 h per chunk. Acceptance: C_d within
the Re 100 hires error (+10 %) and St within 5 %.

```bash
cases/ibm_sphere_re300/setup.sh
flux batch -q pbatch -N 2 -B <bank> -t 3h -n 8 -g 1 --output=build/re300_1.out \
    scripts/tuolumne_batch.sh cases/ibm_sphere_re300 sphere 8
# then startFrom = "sphere0.f00001" in sphere.par and resubmit for chunks 2-4
```

On pdebug (2 nodes, 60 min) use `cases/ibm_sphere_re300/chunk.sh <k> [steps]`
inside each allocation instead: 2000 steps for chunk 1 (JIT), 2500 after, 8
chunks; it sets `startFrom`, keeps each chunk's last checkpoint as
`chunk_<k>.fld` and writes the force history to `build/re300_chunk_<k>.out`.

### 7.4 Single-phase launch (`cases/pilobolus_launch`)

SI units. Air at rest (ρ 1.2, μ 1.8e-5), a box x ∈ [−2, 10] mm
(hires: [−3, 13]), y, z ∈ [−5, 5] mm, far-field u = 0 on five faces and an
outflow at x+; a fine band |y|, |z| < 0.6 mm (hires 0.44) along the flight
path with 0.2 mm elements at N = 5 (40 µm ≈ d/9; hires 0.08 mm at N = 7,
11 µm ≈ d/30), graded outside; 11 760 elements (hires 105 800, 54M points).
The sporangium is an equivalent sphere d = 0.35 mm, ρ_b = 1150, driven from
x = 0.25 mm by the measured history: a half-cosine rise to v_max = 8.6 m/s
in t_rise = 0.22 ms (peak acceleration 6e4 m/s²), then v = v_max −
1300 (t − t_rise); or, with `trajectory = file.csv` (t_us, speed), the
smoothed measurement. The UDF reports x, v, a, the marker force sum F_m, the
force on the body F = F_m + ρ_f V a, the drag coefficient and the
deceleration F/(ρ_b V) that force alone would give; `free_flight = 1`
releases the body at t_rise and reports the deceleration of a dry sphere.
The difference between the measured 1300 m/s² and the dry deceleration is
the sap's contribution, the target of step 5. dt from the CFL on the band's
edge GLL spacing: 1 µs (hires 0.3 µs). The laptop grid needs 8 ranks on
macOS (nek interface < 2 GB per rank). Added mass is irrelevant at
ρ_b/ρ_f ≈ 960; the wake history effect is what the simulation resolves.

Laptop result (prescribed, 1200 steps, 8 ranks, 3.4–6.8 s/step): during
the coasting phase the fluid force on the sporangium is 2.4–3.3 µN,
C_d = 0.785 against Schiller–Naumann 0.832 at Re 185 (6 % low with a marker
slip of 20 % of the body speed on this d/9 grid), and the deceleration that
force alone gives the sporangium is 111 m/s² (93–141). The measured
1300 m/s² is 12x that: **the air accounts for 9 % of the observed
deceleration, the sap must supply the remaining 1190 m/s²**. During the
acceleration phase the marker sum reaches −5.3 µN, of which 2.1 µN is the
inertia of the fluid inside the shell (ρ_f V a at 6e4 m/s²); the force on
the body proper peaks at −4.2 µN. The force carries a sawtooth of ±0.2 µN
with a period of 27 µs = the time to cross one 0.2 mm element at 7.5 m/s:
the grid-crossing noise of 7.2 on a coarse grid (figure
`scripts/pilobolus_launch.py` → `docs/img/pilobolus_launch.png`).

Free flight (`free_flight = 1`, released at t_rise with 8.60 m/s): the dry
sporangium loses only 0.12 m/s in the next 0.96 ms, a mean deceleration of
125 m/s² (C_d 0.70–0.75, 10 % below Schiller–Naumann on this grid), against
the measured 1300 m/s². Both runs agree on the answer to the hand-off's
question: without the sap the sporangium would coast almost undecelerated.

![Pilobolus launch](img/pilobolus_launch.png)

### 7.5 Sap droplets and adhesion (`cases/pilobolus_launch/sap`)

The sap leaves the nozzle as a jet that breaks into 100–150 µm drops with
15–20 µm satellites (We ≈ 0.1 in air: no aerodynamic breakup, so TAB and
KH-RT stay off; τ_p ≈ 40 ms ≫ dt, so the explicit drag is fine). The case
injects that population directly: for t < t_inj rank 0 emits, every step,
the main drops and satellites whose volume adds up to sap_volume · dt/t_inj
(fractional counts carried over), uniformly over the nozzle disc at the
origin, at v_jet along x with a Gaussian lateral spread; `Coupling::inject`
bins them. EL projection width filter_width (2.5e-4, a few drop spacings),
IBM width filter_width_ibm (5e-5) — the split of 7.1.

Adhesion (`Config::attachOnContact`): a droplet sticks to the first body it
touches. In ppiclF's RHS the first stage that finds a contact force calls
`elibm_Attach`: the parcel stores the body index and its offset in the body
frame (`PPICLF_R_JATT`, `JAX..JAZ`), takes the body's velocity at once, and
the momentum it loses, m_p (u_b − v_p), goes to the body through the same
impulse channel as the contact impulse (`JIX..JIZ`). From then on the
parcel's RHS is the rigid velocity at its attachment point (no drag, no
contact; it is inside the no-slip shell), `PlaceMarkers` snaps it to the
rigid position after each step like a marker, its volume still projects to
φ_p, and its mass is added to the body's inertia and weight in the body
update (`attachedMass()`), so a free body decelerates as the loaded
sporangium would. A tether (ligament tension between tail drops and the
body) is the next model if the stuck mass alone does not explain the
measured deceleration; it is not implemented.

Check (`cases/el_ibm_adhesion`): the collision demo with `attach = 1`.
107 of the 200 particles stick (the rest miss the sphere), none bounces or
enters it (closest approach −0.02 d_p, the overlap at which contact is
first detected), the sphere ends at u = 0.276 against 0.271 with elastic
contact (the stuck mass, 2.6x the sphere's excess mass, rides along), and
the total momentum closes to −3.2e-3 of P_0, the same as without
attachment. A first version lost 18 %: free particles pushing stuck ones
(EL–EL contact) got their force but the stuck ones, moving rigidly, passed
no reaction to the body; the stuck particle now feeds that reaction into
the body's impulse channel and uses its rigid velocity in the dashpot.
With `attach = 0` the collision case is unchanged to all digits.

Laptop result (prescribed v(t), 1200 steps, 8 ranks, 3–23 s/step with the
EL work): of the 1011 droplets injected in 0.3 ms (30 main drops, ~980
satellites) 775 are stuck by 0.86 ms and 1005 are still in the box at the
end; the stuck mass is 23.2 µg = 77 % of the sap and **90 % of the
sporangium's own mass** (the 30 nL of sap outweighs the 26 µg sporangium),
reached in a saturating curve: the main drops, which carry the mass, hit
within 0.4 ms, the satellites trickle in until 0.9 ms. The fluid force on
the sporangium during coasting is 1.8 µN against 2.9 µN dry (−36 %,
C_d 0.4–0.6 against 0.79): the sap jet at 12 m/s drags the air behind the
sporangium along and lowers its relative velocity. With the stuck mass
counted as inertia the air alone would decelerate the loaded projectile by
~40 m/s², 3 % of the measured 1300 m/s², less than the dry sphere's 9 %.
Sticking droplets therefore cannot explain the measured deceleration
through their mass or their drag; the momentum they bring is forward
(impacts at v_jet > v_b push the sporangium). What remains is the tension
of the sap ligament/tail between the launched mass and the sporangiophore
(the tether of the paragraph above), or a larger effective cross-section of
the sap disc than the equivalent sphere; both are open. Figure: bottom row
of `docs/img/pilobolus_launch.png` (droplet counts, stuck mass, sap
momentum; the sap curves in the upper panels are the loaded sporangium).

### 7.6 Particle stream at a held sphere (`cases/el_ibm_stream`)

The continuous-injection counterpart of `el_ibm_collision`, as a test bed
for EL-IBM and EL-EL contact before the liquid-bridge force: box 0 < x < 2,
y and z periodic (0..1), inflow u = 0.5 at x = 0, outflow at x = 2,
ν = 0.005 (Re_D 30), IBM sphere D = 0.3 held at (0.8, 0.5, 0.5), one EL
particle per step (d_p = 0.01 = D/30, ρ_p 2000, St 3.7) born at x = 0.1 with
the stream velocity in the mid-plane sheet, |y − 0.5| < 0.12 (birth
positions 1.5 d_p apart). Soft-sphere contact k_n 500, e 0.9, 10 sub-steps,
`attach = 0`. ppiclF removes the particles that leave through the outflow.
Reported every step on rank 0 (`gatherElRows`, `src/elSnapshot.hpp`):
particles in contact, distinct particles ever in contact and ever moving
upstream (the robust collision count, since only a collision sends one
upstream), sphere force and C_d. `scripts/plot_stream.py` (summary, gif),
`scripts/snapshots_to_vtk.py` + `scripts/paraview_el_movie.py --view xy
--color-by contact --state` for ParaView.

Result (2400 steps, dt 5e-3, 0.49 s/step on 4 CPU ranks): 2400 injected,
1445 collided (60 %), 1265 left, ~1130 in the box at steady state from
t ≈ 7; no particle inside the sphere at any snapshot; C_d 4.7 → 2.9 while
the particle-laden wake and the momentum the particles give the gas
develop. A contact lasts about one step, so the end-of-step contact flag
misses some; the upstream count is the one to use. After the collisions the
sheet spreads over the whole periodic z (median |z − z_c| 0.18 at t = 12):
EL-EL contacts and the 3D flow round the sphere scatter the particles, so
the x-y view is a projection. A planar option (zero z force on the
particles) would be the next step for a truly 2D picture.

### 7.7 Cylinder bodies and the quasi-2D droplet stream (`cases/el_ibm_cylinder`)

`Body::length > 0` makes a body a cylinder with its axis along z spanning
that length (the periodic slab thickness): volume πR²L, markers in rings on
the lateral surface (no end caps, `nt x nz`, rings staggered by half a
spacing), contact on the in-plane distance (`elibm_ContactForce` gets an
`icyl` flag, passed through `ppiclc_elibm_SetBodies`), translation in x, y
and spin about z only, I = ½ m R², and the IBM feedback bound uses 2 instead
of 3 (shell volume 2πRLt over πR²L). Everything else (markers, impulses,
attachment) is shared with the sphere.

Case, SI units: slab 30 x 10 x 2 mm (24 x 8 x 1 elements, N 5), air
(ρ 1.2, μ 1.8e-5), inflow 0.5 m/s, outflow, y and z periodic; cylinder
D = 3 mm, ρ 1374, free, at (8, 5) mm; water droplets 100 µm every third
step (3333/s) at x = 2 mm, |y − y_c| < 1.2 mm, mid-plane; k_n 1 N/m, e 0.9,
20 sub-steps; dt 1e-4 with 2 advection sub-cycles (CFL 0.67 at the
cylinder), 0.3 s. The slab must be thicker than the ppiclF ghost cutoff
(~ filter width 0.6 mm; 0.5 mm was refused), hence 2 mm. No gravity (the
plane is horizontal).

Result: 1000 droplets injected, 619 sent upstream by a collision, 756 left,
~250 in the slab; none inside the cylinder; half of the droplets stay within 0.13 mm of
the mid-plane, 90 % within 0.8 mm (EL-EL contacts still scatter them in z). The cylinder accelerates
downstream at ~0.15 m/s² (droplet impulses + drag; mass 1.9e-5 kg), reaching
0.043 m/s and x = 14.7 mm at 0.3 s, and spins weakly (|ω| < 0.02 rad/s).
C_d (on u_in, D, L) 2.2 falling to 2.0 as the cylinder moves with the
stream; the 30 % blockage of the periodic y images raises it above the
unbounded value (~1.4 at Re 100). `scripts/plot_stream.py --scale 1000
--xlim 0 30 --ylim 0 10 --body ...`.

### 7.8 10 m/s droplet stream at a free sphere (`cases/el_ibm_sphere_u10`)

Same udf as the cylinder case (`cyl.udf`, symlinked) with the switches
`body_cylinder 0`, `planar 0`, `periodic_y/z 0` and three additions made for
this case:

- **Inlet ramp** `t_ramp`: the Dirichlet inflow rises linearly from rest to
  `u_in` over `t_ramp` and the field starts at rest. An impulsive 10 m/s start
  blew up within 10 steps.
- **`planar`** (`Config::planar`, `elibm_iplanar`): zeroes the EL z velocity,
  z force and z motion. Needed for quasi-2D slabs because EL-EL contacts in a
  sheet kick droplets across a thin periodic slab (one reached w = 8 m/s and
  blew the run up); unused in 3D.
- **Side boundaries.** With zero-pressure outflow on the y and z faces the run
  blew up at ~6 ms with the velocity maximum on the inlet corner edges (x ≈ 0,
  y or z = 0 or 10 mm), independent of qtl and of the droplets: a 10 m/s
  Dirichlet inlet meeting an outflow face along its edge is not well posed in
  nekRS. The sides are therefore free-stream Dirichlet (`v`, u = u_in). If
  outflow sides are required, smooth the inlet profile to zero at the edges and
  widen the box.

Case, SI units: box 30 x 10 x 10 mm (24 x 8 x 8 elements, N 5), air, inflow
10 m/s ramped over 2 ms, sphere D = 3 mm, ρ 1374, free, at (8, 5, 5) mm;
water droplets 100 µm every 6th step (33 333/s) in a 1.2 mm disc at
x = 2 mm; k_n 500 N/m, e 0.9, 30 sub-steps; dt 5e-6 with 2 advection
sub-cycles (CFL 0.6, a 10-step excursion to 1.34 at 6 ms), 6000 steps =
30 ms, 1.9 s/step on 4 CPU ranks.

Result: 1000 droplets injected, 636 collided (701 bounces), 931 left, 69 in
the box at the end, none inside the sphere. The sphere accelerates at
~21 m/s² to u = 0.63 m/s and x = 17.3 mm at 30 ms: drag on u_in gives
C_d ≈ 0.45 (2e-4 N, ~10 m/s² on the 1.9e-5 kg sphere), and the droplet
impulses (64 % of a 1.7e-4 N momentum flux, returned with e 0.9) supply the
rest. 70 % of the droplets in the box stay inside the injection disc; the
collided ones are scattered to r up to 4.7 mm and leave through the outflow.
Outputs: `scripts/plot_stream.py ... --scale 1000 --xlim 0 30 --ylim 0 10
--uin 10`, `snapshots_to_vtk.py`, `paraview_el_movie.py`.

### 7.9 Liquid bridge (capillary) force (`cases/el_ibm_bridge`)

A pendular liquid bridge between two wetted spheres pulls them together
until it ruptures. `elibm_ContactForce` adds, for pairs with the bridge
switched on, the Willett et al. (2000) closed form

    F = 2π σ R cos θ / (1 + 1.05 Ŝ + 2.5 Ŝ²),   Ŝ = (S/2) √(R/V_b),
    R = 2 r_i r_j / (r_i + r_j),   S = gap (0 while overlapping),

acting along the centre line up to the rupture gap
S_rup = (1 + θ/2) V_b^(1/3) (Lian et al. 1993) and zero beyond it. V_b is
`bridgeVolumeFraction` times the smaller sphere's volume (so a droplet-body
bridge holds a fraction of the droplet). In overlap the spring-dashpot adds
to F(0), so a bridged droplet rests slightly pressed into its partner
(δ = F(0)/k_n). The force is the same routine for EL-EL pairs
(`Config::bridgeEl`, through `EvalNearestNeighbor`) and EL-body pairs
(`Config::bridgeIbm`, the body loop in `SetYdot`); the reaction on a body
goes through the existing impulse channel, so a droplet that the bridge
holds back also pulls the body. `bridgeIbm` replaces `attachOnContact` (the
two are refused together). `ppiclc_elibm_SetBridge` carries σ, θ, V_b/V_p
and the two switches; the EL-EL search radius must be d_p + S_rup
(`Config::bridgeRupture`), which the udf sets.

Limits of this stage: no pair history (a bridge exists whenever the gap is
below S_rup, so two approaching droplets attract before they touch and
cohesion is somewhat overestimated), no viscous (lubrication) term, no
liquid transfer between partners, and no tangential or rolling resistance.
Pair memory would need per-particle partner ids in `rprop`.

Scale for 100 µm water (σ 0.072, θ 0, V_b/V_p 0.1): F(0) 23 µN between
droplets and 44 µN droplet-body (4400 x the droplet weight), S_rup 0.37 d_p.
Such forces need k_n well above the 1 N/m of `el_ibm_cylinder` (the pull
would sink a droplet 0.44 d_p into the body); the case uses 50 N/m with 40
sub-steps (contact time 1e-5 s, 4 sub-steps per contact; 200 sub-steps at
k_n 500 cost 2 s/step).

Case: `el_ibm_cylinder` (0.5 m/s air, free cylinder, 3333 droplets/s, 0.3 s)
with both bridges on, and the same k_n / sub-steps without the bridge for
the comparison (`build/el_ibm_bridge_run.sh <name> <0|1>`,
`scripts/compare_bridge.py`).

Result (0.3 s, 4 ranks, 0.6 s/step): without the bridge 563 of the 1000
droplets collide and 769 leave (231 in the slab); with it none leaves. The
capillary force (23-44 µN) is 3000 x the drag on a droplet (3πμ d_p u_in =
8.5e-9 N), so every droplet that reaches the cylinder sticks, every droplet
that reaches a stuck one sticks to it, and the whole stream builds a
close-packed crust on the upstream half of the cylinder (97 in direct
contact with the body, the rest bridged droplet-to-droplet, hexagonal
packing at 1.01 d_p spacing). The crust slows the air in front, so the
hydrodynamic C_d on the cylinder drops from 2.2 to 1.6-2.0 (the crust
itself is not a solid to the flow), and the cylinder ends 17 % faster
(0.048 against 0.041 m/s) because the captured droplets give it their whole
momentum instead of the 1 - e fraction of a bounce. CFL rose to 0.93 where
the crust displaces the air (qtl). This is the expected regime for
capillary / drag ratio >> 1 (agglomeration); the model earns its keep where
the bridge is weak against the other forces (Pilobolus: sap bridges against
1e3 m/s² decelerations), or with a smaller V_b, larger θ, or a pair history
that lets a bridge form only on contact.

### 7.10 Hemisphere bodies

`Body::hemisphere` makes a body a solid hemisphere of `radius`: dome on the
body +z side, flat face at z = -3R/8, with `Body::x` the centre of mass
(the sphere centre is 3R/8 behind it on the axis). `Body::setAxis(dir)`
orients the axis in the lab; `Body::axis()` returns it. Volume 2/3 πR³.

- **Markers.** The upper half of a sphere's Fibonacci set (share 2πR²/n_d
  each) plus staggered rings on the flat face (share πR²/n_f), both relative
  to the centre of mass; the marker count follows `markerSpacing` as for the
  sphere. The fluid side is unchanged (direct forcing per marker).
- **Contact and bridge.** `elibm_SurfaceGap` returns the signed distance
  from a droplet centre to the surface and the outward normal: on the dome
  side the sphere formula, behind the flat face the plane, outside the rim
  the rim circle (continuous across the three regions). `elibm_ContactForce`
  now takes the body index (0 for an EL-EL pair) and gets the gap and normal
  from it, so the sphere and cylinder paths are the old ones.
- **Rotation.** The contact impulse on a body now carries its moment about
  the centre of mass (`impulseTorque`, buffer slots 10-12; zero for a sphere
  since the normal passes through the centre). A hemisphere integrates
  Euler's equations in the body frame with I = diag(83/320, 83/320, 2/5) m R²
  (about the centre of mass), then the Rodrigues update of `rot`; spheres
  and cylinders keep the scalar inertia.
- **Output.** `body.csv` gained `shape, ax, ay, az`; `snapshots_to_vtk.py
  --body-surface` meshes the hemisphere along the axis, and the ParaView
  movie uses `body_surf.pvd` when it exists. `scripts/check_hemisphere.py`
  checks that no droplet centre ends up inside the body and prints the axis
  history.

Cases: `body_hemisphere = 1` in the stream cases (dome downstream, flat face
towards the inlet and the droplets) and `hemisphere = 1` in
`pilobolus_launch` (radius `hemisphere_radius`, or with 0 the same volume as
the d = 0.35 mm sphere, R = 0.22 mm; dome forward, flat face towards the
nozzle and the sap). C_d is then taken on the hemisphere's frontal width.

Check (`build/el_ibm_hemi_smoke`, `el_ibm_sphere_u10` with `body_hemisphere
= 1`, 600 steps = 3 ms): 339 markers, stable (CFL 0.51), 100 droplets
injected, 41 hit the flat face and 66 were sent back; the deepest droplet
overlap is 5.6 µm = 0.06 d_p (the 10 m/s impact overlap u √(m/k_n) =
0.1 d_p), no droplet centre inside the body; off-axis hits spin the body to
|ω| ≈ 1-2 rad/s while the axis stays within 0.002 rad of x over 3 ms.
Regression: the cylinder case (`el_ibm_bridge` without the bridge, 200
steps with contacts) reproduces the previous log to roundoff.

### 7.11 Hemispherical sporangium with liquid bridges (`cases/pilobolus_launch/sap_hemi`)

The sap case of 7.5 with the sporangium as the measured cap and the droplets
held by capillary bridges instead of sticking:

- Yafetto et al. 2008 give no sporangium dimension in the text or Table 1
  (speeds, accelerations, ranges, pressures only). On their Video S3 the cap
  is 350-400 µm wide and 150-300 µm high (hand-off, ±25 % scale), so the body
  is a solid hemisphere of R = 0.19 mm (`hemisphere_radius`; width 0.38 mm,
  height 0.19 mm, 16.5 µg against 25.8 µg for the equal-volume sphere of
  7.4), dome forward, flat face towards the nozzle.
- The jet on the video is 50-100 µm thick: nozzle radius 37.5 µm (7.5's
  150 µm nozzle was the stalk width). The main drops stay 120 µm (≈ 1.9 ×
  the jet diameter, the Rayleigh-Plateau drop of a 75 µm jet); t_inj = 0.57
  ms makes the injected volume flux equal to the jet's (30 nL / (π r_n² v_jet)),
  so consecutive main drops are 0.23 mm apart instead of touching.
- Injection is now a non-overlapping train: every step rank 0 gathers the
  drops within 2 d_main of the nozzle (`gatherElRows`) and places each new
  drop at a random point of the nozzle disc and of the step's travel that
  clears all of them by the radii plus one step of jet travel, deferring it
  otherwise; satellites would only be emitted in the gaps behind a main
  drop. Before this, satellites were created inside the main drops (the
  nozzle disc is smaller than a main drop) and the contact spring threw them
  out at 100-180 m/s; the 7.5 run had the same overlap.
- No satellites (`sat_fraction = 0`, a few % of the volume): without
  coalescence a satellite near a main drop is pulled onto its front by the
  bridge (F_max = 2πσR_eff ≈ 7 µN on 3 pg: 12 m/s in 5 µs) and is then
  squeezed out at 40 m/s when that drop hits the face (k_n 200 lets the
  120 µm drop sink 24 µm into the face, engulfing the 18 µm satellite; k_n
  2000 still ejects it from the wedge). A merge-on-contact model is the
  next step if satellites matter.
- Contact: `attach = 0`, `bridge_el = bridge_ibm = 1` (σ 0.072, θ 0, V_b/V_p
  0.1: rupture gap 45 µm = 0.37 d_main, F_max 27 µN drop-drop and 41 µN
  drop-body against a drop weight of 9 nN), k_n 2000 (a drop hitting the
  face at 12 m/s sinks 7.6 µm, bridge sink 20 nm), e = 0.05 (wet contact,
  the hand-off's "perfectly inelastic"), 10 substeps (contact period 4.2 µs).
  The main drops hit the face while the sporangium is still slow, stop there
  (bridge + inelastic) and ride on it; the first one blocks the nozzle for a
  few tens of µs until the body has moved on (deferred drops are reported).

Run (`build/sap_hemi`, 8 ranks, 1200 steps = 1.2 ms, 12.9 s/step, CFL ≤
0.60, 555 markers): 33 main drops carry 29.9 of the 30 nL (one deferred at
the end), none ends inside the body (deepest overlap 4.3 µm = 0.04 d_main,
`check_hemisphere.py`), the axis stays on x. The drops reach the face while
the sporangium is still slow, stop there and ride on it: at the end 13 of
the 31 drops in the domain are within the bridge reach of the surface and 16
move with the body (|Δu| < 1 m/s), 11 are still in the train behind it and
5 have slipped round the rim onto the dome (the jet is narrower than the
cap, so a drop that lands off-centre is pulled round the rim by its bridge).
Fluid force during coasting −2.94 µN, +3 % against the dry sphere (the
hemisphere's C_d on its 0.38 mm width is 0.65–0.75 against 0.80 for the
sphere; the sap train behind it no longer lowers the drag as in 7.5, where
the sap disc of 775 stuck drops shielded the sphere by 36 %), so the air
alone would decelerate the lighter 16.5 µg cap at 178 m/s²: still 14 % of
the measured 1300. The sap momentum peaks at 0.27 nN s at 0.65 ms and falls
as the drops on the body decelerate with it. Compared with 7.5, the bridge
model holds about the same sap on the body (13 drops = 11.8 nL = 71 % of
the body mass, against 90 % stuck there) without the attachment switch.
Figure `docs/img/pilobolus_launch.png` (red), movie
`docs/img/pilobolus_sap_hemi.gif`, ParaView `build/sap_hemi/snapshots/{el,
body,body_surf}.pvd` + `launch.nek5000`.

**Position and speed against the Video S3 track** (`scripts/pilobolus_trajectory.py`
→ `docs/img/pilobolus_trajectory.png`; track `Spore/results/trajectory.csv`,
63 frames at 20 µs, 15.3 px/mm, release at frame 122.25 per the force
analysis, so t = 0 is the release and x = 0 the rest position; the hollow
markers rescale lengths and speeds by 15.3/20 for the morphology-based
20 px/mm that the prescribed profile was built on). Both runs (dry sphere of
7.4 and sap_hemi) drive the body with the same half-cosine, so their
prescribed curves coincide; the dashed curves integrate a_f alone from
t_rise as an air-only free flight.

| | video 15.3 px/mm | video 20 px/mm | prescribed | air only (hemi / sphere) |
|---|---|---|---|---|
| peak speed [m/s] | 11.2 at 0.22 ms (SG7) | 8.6 | 8.6 at 0.22 ms | 8.6 |
| speed at 1.2 ms [m/s] | 9.0 | 6.9 | 7.3 | 8.42 / 8.49 |
| position at 1.2 ms [mm] | 11.7 | 8.9 | 8.75 | 9.28 / 9.32 |
| flight deceleration [m/s²] | 1550 (fit > 0.3 ms; 1592 ± 103 in the force analysis) | 1180 | 1300 | 179 / 111 |

![Pilobolus trajectory](img/pilobolus_trajectory.png)

At 20 px/mm the prescribed profile lands within 0.2 mm and 0.4 m/s of the
track at 1.2 ms, but it reaches full speed too late: the video has the cap at
its plateau within ~0.1 ms (SG7) and, filter-free, at 10 m/s within 40 µs,
whereas the half-cosine takes 0.22 ms, so the simulated body trails the
track by 0.4 mm over the first 0.4 ms. The 0.22 ms "peak" came from the
7-frame Savitzky–Golay smoothing of the launch, which the force analysis
flags as an artifact; a next prescribed run should rise in ≤ 40 µs
(≥ 2.5e5 m/s², the paper's 2.1e5). The air-only curves restate the
conclusion of 7.4 and 7.11: with the fluid force alone the body would still
be at 8.4–8.5 m/s at 1.2 ms against the measured 6.9 (20 px/mm) or 9.0
(15.3 px/mm) from a correspondingly higher launch speed; the measured
deceleration is 6.6× (hemisphere) to 10.7× (sphere) what the air supplies.

### 7.12 Continuous sap jet on Tuolumne: liquid bridges on vs off (`cases/pilobolus_launch/sap_jet_tuo`, `sap_jet_tuo_nobridge`)

The 7.11 setup at the Fischer et al. 2010 size (d 282 µm, 16.13 µg, hemisphere
of the same frontal width, prescribed Video S3 speed at 15.3 px/mm) with the
40 nL of sap injected as a continuous jet: 4 889 parcels of 25 µm packed
without overlap in a 100 µm disc at the body's rear, 15 m/s, until 0.34 ms.
Box 15 × 14 × 14 mm (x −2..13), 75 × 14 × 14 elements of 0.2 mm, N 5, dt
0.8 µs, 1 563 steps to 1.25 ms, 4 MI300A GPUs (one node). The two runs differ
only in `bridge_el`/`bridge_ibm` (1/1 vs 0/0). Projection FWHM 100 µm; the
no-bridge run blew up at step 1 200 (0.96 ms, see below) so its comparison
stops there. Post-processing: `scripts/pilobolus_jet_compare.py` (figure and
parcel gif), `scripts/snapshots_to_vtk.py --body-surface` (solid hemisphere from the
body centre and axis; `body.pvd` alone is one point), `scripts/paraview_jet_movie.py` (velocity-magnitude midplane
with the parcels, camera following the body).

![bridges on vs off](img/pilobolus_jet_compare.png)

![parcels, side and rear view](img/pilobolus_jet.gif)

Movies: `img/pilobolus_jet_bridges.mp4`, `img/pilobolus_jet_nobridges.mp4` (camera following the body) and `*_lab.mp4` (fixed lab frame, the body flies across).
`img/pilobolus_jet_vs_videoS3.mp4` stacks the Video S3 tracking panel
(Yafetto et al. 2008, CC BY; x −4…12.5 mm, y −1…3 mm about the launch point,
20 µs per frame) over both simulations rendered in the same lab window
(`paraview_jet_movie.py --lab -4 12.5 -1 3 --size 1268 316 --sync --legend left
--cmap white-blue`, then `scripts/pilobolus_jet_vs_video.py`). `--sync` draws one
frame per fluid checkpoint (80 µs) so parcels, body and velocity field are at
the same time; the no-bridge run holds its last frame after 0.96 ms. The simulated body runs 0.3 mm ahead of
the tracked centroid at 0.7 ms; the white band left of −2 mm is outside the
fluid box.

![Video S3 vs runs](img/pilobolus_jet_vs_videoS3.png)

`scripts/pilobolus_jet_vs_video_plot.py` puts the tracking (`trajectory.csv`)
against the two runs. Position and speed agree by construction (the runs
prescribe the tracked speed; the 0.25 mm start offset is removed). The
acceleration panel is the physics: from 0.4 ms on the tracking decelerates by
1 470 m/s² on average (per-frame values swing ±2 500 m/s² at a 0.3 ms period,
tracking noise at 65 µm/px), while the fluid force on the body in the runs
gives −269 m/s² with bridges and −176 m/s² without, 18 % and 12 % of the
measured value. Air plus the sap's drag on the cap do not explain the
measured slowdown; the rest has to come from the tether to the vesicle, the
sap mass the cap carries (the tracked blob is cap + sap), or the tracking
itself.

The a_f above is the fluid force alone: for a prescribed body the C++ step
only read the hydrodynamic force into the report, and the contact impulses
the parcels put on the body (spring-dashpot plus bridge, `rprop(JIX)` in
`ppiclf_user_elibm.f`) were summed into `contactOnBody` only for a free body.
Now the step sets `contactOnBody` and the new `bridgeOnBody` (bridge part
alone, `elibm_bimp`, reduced in its own `MPI_Allreduce` so the body sums keep
their reduction order) for fixed and prescribed bodies too, the EL–IBM
impulse carries the parcel weight rnp like the EL–EL one (weight 1 in every
case here), and `launch.udf` reports `Fc` (total contact force on the body),
`Fbr` (its bridge part), `a_c = F_c/(ρ_b V)` and `a_tot = a_f + a_c`. The
contact force on a prescribed body is by construction minus the sum of the
impulses applied to the parcels in the same step (one MPI reduction of the
per-parcel `rprop(JIX)` divided by dt). On the 8-rank smoke case
(`build/sap_jet_smoke_b`, 80 µs) the jet still rams the accelerating cap,
so a_c is +6 000…+9 000 m/s² (spring +400 µN, bridges −300 µN); the
0.4–1.25 ms values need the 200 µm tuo reruns below.
The free-body cases `el_ibm_collision`, `el_ibm_sphere_u10` and
`el_ibm_bridge` (240/400/300 steps on 4/8/8 ranks) print bit-identical
report lines before and after the change, except the last digit of the
fluid momentum in `el_ibm_collision` (two runs of the unmodified code
disagree on it too) and 1e-13 N in the cancelling y/z force components of
`el_ibm_sphere_u10` at four of its 20 reports (body position, speed and
parcel momentum identical throughout). The impulse weight is `wimp*(JVOLP/(π/6 dp*dp*dp))`, in
the order `elibm.hpp` fills `JVOLP`, because gfortran's `dp**3` makes the
existing `rnp` 1 ulp off 1 and that ulp grew to 0.5 % in the bouncing
bridge case by step 300.
`pilobolus_jet_compare.py` and `pilobolus_jet_vs_video_plot.py` read the new
columns (a_c dotted, a_f + a_c dashed) and leave them nan on older logs.

| window | bridges on: C_d, −a_f [m/s²], slip rms [m/s] | bridges off: C_d, −a_f, slip |
|---|---|---|
| 0.4–0.6 ms | 0.83, 313, 0.44 | 0.47, 177, 0.27 |
| 0.6–0.96 ms | 0.77, 259, 0.37 | 0.52, 175, 0.23 |
| 0.96–1.25 ms | 0.78, 241, 0.35 | (unstable) |

What the two runs show:

- With bridges the sap stays a coherent thread 0.1 mm thick and up to 2.5 mm
  long behind the body (the jet is faster than the body, so it folds up
  against the rear face and is held there by the bridges). Without bridges
  the parcels bounce off the rear face (restitution 0.05, so they stop in the
  body frame) and spread into a cloud of ±1.5 mm around the body; some pass
  it on the sides.
- The fluid force on the sporangium itself is 1.6× larger with the bridges
  (C_d 0.8 vs 0.5). Without bridges the cloud of 4 900 parcels drags the air
  around the body forward at the body speed (the slip rms is lower), which
  recovers the base pressure; the compact thread leaves the wake alone. Both
  are far below the measured 1 592 m/s² deceleration, as in 7.4 and 7.11.
- The sap carries 530 µg m/s of momentum at the end of injection, 3.7× the
  sporangium's 145 µg m/s: the jet, not the cap, holds most of the launch
  momentum, and where it ends up (tether, satellites) decides the range.
- No-bridge instability: the CFL rose from 0.58 at step 1 120 to 0.69 at
  1 177 and then doubled every 5 steps. The parcels were fine (max 15.2 m/s,
  no contact spikes); the fluid blew up where up to 30 parcels sat in one
  (100 µm)³ behind the body (1 157 within 0.2 mm). The drag reaction on the
  air, −K (u_f − u_p), is an explicit extrapolated source in nekRS, and with
  the parcel mass 200× the air mass of the cell and FWHM 100 µm its
  K dt / m_air reached ~0.1–0.2, the EXT stability edge. Remedy (commit
  307d1df): `filter_width` 2.0e-4 in both cases (the margin scales with
  FWHM³, and the GLL spacing of 23–57 µm resolved a 100 µm Gaussian with two
  points anyway). The 200 µm reruns are the reference pair; the 100 µm
  bridge run stays as the filter-sensitivity check.
- Speed: 1.5–1.9 s/step with 4 900 parcels after patch 0007 (8 s before),
  32 min for the whole run on one node.

**200 µm reruns with the contact force (2026-11-07…10, commits 9662cbb, 8ef4157).**
Four cases went to Tuolumne: the prescribed pair and a free-flight twin of each
(`sap_jet_tuo_free`, `sap_jet_tuo_free_nobridge`: prescribed for the 35 µs
launch, then a free body under F_air + F_liquid + F_g). Only the bridge runs
finished. `scripts/pilobolus_jet_accel_table.py` averages the report columns
over the hand-off windows (prescribed, bridges on; measured in-flight
deceleration −1 592 ± 103 m/s²):

| window [ms] | a_f | a_c | a_f + a_c | F_c [µN] | F_br [µN] |
|---|---|---|---|---|---|
| 0–0.34 | −401 | +14 553 | +14 152 | +235 | −486 |
| 0.4–0.6 | −316 | +13 766 | +13 450 | +222 | −636 |
| 0.6–1.25 | −264 | +10 422 | +10 159 | +168 | −707 |

![a_f, a_c, a_f + a_c](img/pilobolus_jet_accel.png)

The air gives 17–25 % of the measured deceleration, as before. The contact
force is *positive* and 6–9× the measured deceleration: the bridges pull the
cap back by 0.5–0.7 mN, but the spring repulsion of the parcels hitting the
rear face (+0.9 mN) is larger. The cause is the premise, not the model: the
jet (15 m/s, 40 µg, 600 µg m/s) is faster than the tracked cap (9–10 m/s,
16 µg, 160 µg m/s), so it keeps catching up and ramming the face for the
whole 1.25 ms. Released after the launch ramp, the free-flight cap is
accelerated by the jet from 10.3 to 12.7 m/s by 0.6 ms (the momentum of cap
plus sap shared at 13.6 m/s is the upper bound), keeps that speed (a_f
−353 m/s², a_c ≈ 0 once the jet has ended) and leaves the box through the
x = 13 mm outflow at 1.1 ms:

![free flight vs Video S3](img/pilobolus_jet_free_vs_videoS3.png)

So with the sap launched faster than the cap no deceleration can come out of
the contact; the next cases need the sap speed tied to the cap (same speed,
or the sap speed read off the video) before a_c means anything.

The no-bridge pair did not survive: the 200 µm prescribed run diverged at
step 284 (0.23 ms), *earlier* than the 100 µm run (step 1 177), reproducibly
(two runs, CFL 1.01 at step 284 and 76 at 316 in both), so the FWHM³ margin
argument above was wrong, or not the whole story. The report line now
carries `phi_max`, `FU_max` and `div_max` (maxima of the projected φ_p, of
F_EL/(1 − φ_p) and of the continuity source, `Coupling::sourceExtrema()`),
and the casedata `phi_max` caps φ_p in both terms (default 0 = off, results
unchanged). The rerun with the diagnostics ruled φ_p out: φ_p stayed at 0.16
and the EL source at 5.2e5 N/m³ while the CFL doubled every 5 steps, and the
continuity correction is off in these cases. The remaining candidate is the
parcels piled against the moving face (no bridges, restitution 0.05): their
drag source, projected with a 200 µm FWHM, reaches inside the 178 µm cap,
where it works against the IBM forcing every step. Unverified; needs the
fluid field at step 300 (not kept) or a run with the EL source masked inside
the bodies. The free no-bridge case waits for that.

**Jet at the cap's speed (`sap_jet_tuo_vcap`, `_vcap_free`, 2026-11-10, commit
7349ae6).** `v_jet = 0` emits each parcel at the cap's speed of the moment
(t_inj 0.51 ms for the same 40 nL). Both runs finished; the sap never touched
the cap (a_c = 0 throughout): a_f −381/−257/−252 m/s² (prescribed) and
−353/−253/−267 (free) over the three windows, 16–24 % of the measurement; the
free cap slows from 10.0 to 9.66 m/s by air alone (tracked: 10.5 → 9.0).

![jet at cap speed vs Video S3](img/pilobolus_jet_vcap_vs_videoS3.png)

The snapshots show why. The parcels leave the nozzle at ~10 m/s and form a
dense thread that keeps 10.15 m/s (prescribed run) / 9.66 m/s (free) for
the whole 1.25 ms: in the thread the parcels entrain the air and shield each
other, so the thread hardly decelerates (a single 25 µm drop at 10 m/s would
lose speed at 10⁴ m/s²). Its front rides 0.5–0.6 mm behind the cap face
(the 0.25 mm start gap plus what opens during the 35 µs launch ramp, when
the cap out-accelerates the sap); in the prescribed run the tracked
deceleration lets it close to 0.10 mm by 1.25 ms, in free flight the gap
stays at 0.67 mm. So a sap thread flying with the cap cannot decelerate it:
it carries no drag to hand over. Injecting at the cap's rear face instead
would attach the thread but change nothing else (the thread would still
stream at the cap's speed).

What the measurement needs is a force of 1 592 m/s² × 16.13 µg = 26 µN on
the cap. A liquid thread anchored at the sporangiophore transmits its
capillary tension, πRσ = σπd/2 (surface tension 2πRσ minus the Laplace
pressure over the cross-section): 11 µN for a 100 µm thread, 17 µN at
150 µm, the order of the measured force on top of the 4–5 µN of air. An EL
chain of Willett bridges cannot model that tether: anchored at the nozzle
it breaks at the 9 µm rupture gap within a microsecond of the launch,
whereas a real thread stretches and drains from the vesicle. The next model
is therefore a tether force on the body, F = −T x̂ with T = σπd_t/2 while
the thread holds (its length or lifetime from the video), reported like
a_c, free flight or prescribed.

#### Jet thrust on a held cap (`sap_jet_tuo_fixed_{sph,hemi}[_nobridge]`, 2026-11-11)

Before any launch model, the "jet pushes the sporangium" term on its own: the
cap is held at x_start = 0.25 mm (`v_max = 0`, no trajectory) and the 40 nL
jet hits it at 15 m/s for 0.34 ms (t_inj = V/(πr_n²v)), then 0.16 ms of
drainage; the sphere (d 282 µm) and the equal-volume hemisphere, each with
and without liquid bridges; four pdebug runs of 625 steps, ~20 min on 4
MI300A. The reference is the jet's momentum flux ρπr_n²v² = 1.78 mN
(a_c = 1.1 × 10⁵ m/s² on 16.13 µg; the measured launch ramp 0 → 10 m/s in
35 µs is 2.85 × 10⁵).

| case | F_c (mN), 0.05–0.34 ms | F_c / (ρπr_n²v²) | F_br (mN) | a_c (10⁵ m/s²) | F_c after injection (mN) |
|---|---|---|---|---|---|
| sphere, bridges | 1.26 (0.8–2.0) | 0.71 | +0.07 | 0.78 | 0.15 (F_br +0.69) |
| sphere, no bridges | 0.97 (0.6–1.4) | 0.55 | 0 | 0.60 | 0 |
| hemisphere, bridges | 1.54 (0.7–2.3) | 0.86 | −1.43 | 0.95 | 0 (F_br −0.57) |
| hemisphere, no bridges | 1.67 (0.9–2.3) | 0.94 | 0 | 1.03 | 0 |

![jet thrust on a held cap](img/pilobolus_jet_fixed_force.png)

- The flat face takes almost the whole momentum flux (0.94 without
  bridges; e = 0.05, so no rebound to add). The sphere deflects the parcels
  around itself and keeps only 55–71 %. The range in brackets is the
  20-step sampling of the impulsive spring contacts.
- Bridges change the split, not the total, on the hemisphere: the parcels
  held on the face are compressed by the ones behind (spring part 2.97 mN)
  and the bridges pull back −1.43 mN; net 1.54 vs 1.67 mN. On the sphere
  the bridges hold a wetted layer that raises the thrust 0.97 → 1.26 mN and
  leaves 0.15 mN after the jet stops (a film pulled around the sphere).
- Launch budget: at 15 m/s the jet alone gives 0.6–1.0 × 10⁵ m/s², 20–35 %
  of the measured ramp. With F ∝ v², the hemisphere needs v_jet ≈ 25 m/s to
  deliver the 2.85 × 10⁵ m/s² by thrust alone (the paper's mechanism adds
  the vesicle pressure acting on the sporangium directly).
- Both no-bridge runs finished (phi_max 0.13/0.18). The step-284 CFL
  blow-up of the moving no-bridge run (above) therefore needs the moving
  body: the parcel pile travelling with the IBM face, not the pile itself.
- The movie `img/pilobolus_jet_fixed.mp4` (the parcel-movie script without
  `--video`) shows the sphere wrapped by a parcel sheath that streams off
  downstream, and the hemisphere splashing the parcels radially off its
  face.

#### Cap launched from rest by the jet (`sap_jet_tuo_free0_{sph,hemi}`, 2026-11-11)

The free twins of the held cases (`free_flight = 1`, `t_rise = 0`): the cap is
released at rest on the first step and only the 15 m/s, 40 nL jet pushes it
(bridges on). This is the "jet pushes the sporangium" mechanism on its own.

| | sphere | hemisphere | measured (Video S3) |
|---|---|---|---|
| v at 80 µs (m/s) | 3.8 | 4.5 | 10.5 |
| time to 10 m/s (ms) | 0.48 | 0.48 | 0.035 |
| mean a, 0–0.34 ms (m/s²) | 2.4 × 10⁴ | 2.9 × 10⁴ | 2.85 × 10⁵ (0–35 µs) |
| mean F_c, 0.05–0.34 ms (mN) | 0.32 | 0.33 | held cap: 1.26 / 1.54 |
| v at 0.5 ms (m/s) | 10.15 | 10.15 | 9.9 (decelerating) |

![cap launched by the jet](img/pilobolus_jet_free0.png)

- The jet alone launches the cap ten times too slowly: 10 m/s at 0.48 ms
  instead of 35 µs. The thrust falls from the held-cap 1.3–1.5 mN to
  0.33 mN as soon as the cap moves, because the relative speed drops
  (F ∝ (v_j − v)²): at 4 m/s only half the momentum flux is left, at 8 m/s
  a fifth. Sphere and hemisphere differ only in the first 0.15 ms (the flat
  face takes more of the early impulse); from 0.24 ms on both follow the
  same v(t).
- The cap keeps accelerating after the injection ends at 0.34 ms: the
  15 m/s thread behind it is still arriving, and it reaches 10.15 m/s at
  0.5 ms, close to the jet speed, where the thrust vanishes. With no tether
  or vesicle pull this would be the launch speed.
- The movie `img/pilobolus_jet_free0.mp4` shows the sap riding with the
  cap: a wetted shell on the sphere, and on the hemisphere a disc of sap
  spreading from the face, like the sap disc in the video, fed by the
  thread. Nothing stays behind at the nozzle.
- Conclusion: the measured 35 µs ramp needs the vesicle pressure acting on
  the sporangium directly (the paper's first term); the jet contributes
  about a tenth of it. A launch model therefore prescribes the ramp (as the
  earlier cases do) or applies the pressure as a force on the cap and the
  sap over t_rise, and the jet's job in the model is the sap disc and
  thread it leaves on and behind the cap.

The no-bridge twins (`sap_jet_tuo_free0_{sph,hemi}_nobridge`) launch the cap
the same way or faster (hemisphere 9.9 m/s at 0.32 ms vs 9.0 with bridges,
which pull back; sphere 8.1 vs 9.0) and then diverge at step 459 / 478
(0.37 / 0.38 ms), the "Unreasonable FLUID CFL" abort of the moving no-bridge
run above. The growth is in the fluid, not the parcels: the parcel speeds
stay ≤ 15.5 m/s to the last snapshot, no parcel is in contact, phi_max
0.13–0.16 and div_max 0, while the fluid CFL creeps from 0.6 (step 400) to
0.95 (420, the last injected parcel), 1.5 (438) and then doubles every
three steps. The held no-bridge caps and every bridge run are stable, so
the trigger needs a moving body with loose parcels against it; what the
fluid does there is not visible without checkpoints every few steps
(restart from the step-400 checkpoint with `checkpointInterval = 5` would
locate it). Since a wet cap in a wet jet has bridges, the bridge runs are
the physical model.

**Resolved (2026-11-12): the divergence is the time step, not the
coupling.** Two tests. (1) `el_mask_gap` (commit 3b53a86) drops the EL
momentum source inside a body plus a gap outside its surface: with gap 0
and 50 µm the no-bridge hemisphere still blows up (step ~410 vs 478, the
sphere at 460 vs 459), the dropped integral is 0.3 µN (7 % of the fluid
force) and FU_max stays at 5e5 throughout, while the bridge control with
the mask ends at 10.12 m/s vs 10.15 without. The EL source near the body is
not the trigger. (2) The report line now carries the fluid velocity maximum
and its position relative to the body (`umax ... at`, commit 3c12e55). It
sits on the axis 0.3–2 mm behind the cap, inside the sap thread, and grows
with the cap speed from 10.6 m/s (0.03 ms) to 17.5 m/s (0.16 ms): the air
in the thread overtakes the 15 m/s the design dt was set for, CFL 0.61–0.67
instead of 0.52, above what nekRS's extrapolated advection tolerates with a
dense explicit EL source on top. `sap_jet_tuo_free0_hemi_nobridge_dt4`
(dt 4e-7, 1250 steps) runs to the end with CFL ≤ 0.30 and the same umax
history step for time (17.2 m/s at 0.32 ms in both). The held caps stay
below the threshold (no wake acceleration), the bridge runs chain the thread
into a smooth source, hence "moving body plus loose parcels". Rule for the
next cases: dt 5e-7 (CFL ≈ 0.38) or nekRS `targetCFL = 0.4`; the bridge
runs above sat at CFL ≈ 0.6 and stayed stable, so their results stand.
Loose sap also launches faster: 11.07 m/s at 0.5 ms vs 10.15 with bridges
(the sap hits and leaves instead of riding along as mass).

### 7.13 What the sap does in Video S3: sheet metrics (`scripts/pilobolus_video_sheet.py`)

Target numbers for the sap model, measured on the Video S3 panel of
`sporangium_tracking.mp4` (50 000 fps, 65 µm/px, upsampled 2.5x in the
movie; `docs/data/pilobolus_video_sheet.csv`, overlay
`img/pilobolus_video_sheet_overlay.png`). Background-subtracted dark
pixels with the tracked sporangium (r 0.3 mm) and the thread removed;
columns taller than 0.4 mm are the sheet. The lower rim leaves the field at
y = −0.9 mm, so the radius is the upper rim.

![sheet metrics](img/pilobolus_video_sheet.png)

| quantity | value |
|---|---|
| sheet appears | between t = 0 and 20 µs, already 1.3 mm tall (upper rim 0.8 mm: ≥ 40 m/s radial) |
| radial speed of the rim | 6 m/s (20–100 µs), 1.8 (100–200), 0.5 (200–300), 0 after 300 µs |
| final radius | 1.5–1.6 mm (upper rim), reached by 200 µs, no measurable retraction |
| sheet centre speed | 8.3 m/s (100–440 µs), constant; sporangium 10.7 m/s over the same window |
| sheet position | at the sporangium (centre 0.1 mm *ahead* of the tracked centre) until 60 µs, at its rear face by 180 µs, then falls behind at 2.4 m/s: 0.8 mm at 440 µs |
| shape | continuous film to ~150 µs, radial ligaments with beads 200–450 µs, breaks up (pixel count collapses) at 460–520 µs |
| film thickness (if 10–50 nL over r 1.5 mm) | 1.4–7 µm |

Reading. (1) The sheet is not made by a jet hitting the cap after launch:
it exists within one frame of t = 0, centred on the sporangium, with a
radial speed far above the 15 m/s the jet picture allows. It is the
vesicle burst expelling sap radially while the sporangium leaves. (2) It is
towed, not pushed: it moves at a constant 8.3 m/s without the deceleration
a 3 mm disc in air would show (a solid disc of 20 µg at 8 m/s would lose
~4 m/s in 0.4 ms), so it is perforated/ligamented and hangs on the thread.
(3) Surface tension never pulls it back: the radius saturates and holds;
what looks like "pulled toward the sporangium" is the arms being towed
while the sheet falls behind. Its role is to hold the film together, then
to break it into ligaments and drops. (4) A sap mass of 20 µg at 8 m/s
carries momentum comparable to the sporangium's (16 µg × 10.7 m/s).

Implications for the model: the sap initial condition should be a thin
disc at the sporangium with a radial velocity of order 40 m/s at t = 0 and
an axial velocity near the sporangium's, tethered to the thread, rather
than a jet from a nozzle at rest; a 1–7 µm film cannot be a cloud of 25 µm
parcels, so parcels of ~5 µm (or a sheet surrogate) are needed to carry
its area; and the comparison metrics are the rim radius r(t), the
sheet–sporangium lag Δx(t) and the break-up time, not the picture.

### 7.14 Wet liquid-parcel model (`cohesion_model = 1`, `cases/pilobolus_launch/sap_jet_tuo_free0_hemi_wet`)

The runs of 7.11–7.12 bracket two extremes: with the pendular bridge the
sap is a short-ranged granular chain (rupture at 9 µm), without it a
bouncing granular gas. Both are grain models. The Willett bridge describes
a little liquid between two *solid* grains; here the parcels *are* the
liquid, whose cohesion is the surface tension of the thread or film they
form. `cohesion_model = 1` keeps the same pairwise machinery (ppiclF
neighbour list, `elibm_ContactForce`, body gap through `elibm_SurfaceGap`)
with a liquid bond instead:

* bond force `cohesion_factor` σ π d_eff / 2 — the capillary tension of a
  liquid thread of diameter d_eff = 2 r_i r_j/(r_i + r_j) (d_p against a
  body) — flat up to half the rupture gap and falling linearly to zero at
  `rupture_gap` (absolute; here one parcel diameter, 25 µm, against
  Willett's 9 µm). No pair history, as before.
* wet contact: the spring-dashpot keeps e = 0.05, and `tangential_damping`
  (fraction of the normal dashpot) damps the slip velocity in overlap, so
  parcels landing on the face or on each other neither bounce nor slide
  freely.
* `bridge_el`/`bridge_ibm` and `sigma` keep their meaning; the Willett
  path (`cohesion_model = 0`, default) is untouched and the other cases are
  unaffected.

Magnitudes for 25 µm parcels: bond 2.8 µN (Willett at contact: 5.65 µN,
but gone at 9 µm), parcel mass 8.2 ng, bond acceleration 3.4e5 m/s²;
spring equilibrium sink under the bond 14 nm. The search width becomes
d_main + rupture_gap = 50 µm.

The test case is the jet-launched hemisphere of 7.12 (`free0_hemi`) at
dt 5e-7 (CFL ≤ 0.4 for the 17.5 m/s sap thread) with the wet model. What
to compare with the bridge and no-bridge twins: launch speed, F_c on the
face, whether the sap holds a disc on the face and a thread behind it, and
the Video S3 metrics of 7.13 (rim radius, lag, break-up). The theoretical
basis and the calibration tests (thread tension σπd/2, Rayleigh–Plateau
break-up time, Taylor–Culick rim speed) are collected in 7.15 once the
literature survey is in.

### 7.15 Theoretical basis: pairwise-force cohesion (`cohesion_model = 2`, `scripts/pf_cohesion_calibration.py`)

The survey in `docs/notes/liquid_parcel_literature.md` gives the models
that make pairwise-interacting particles behave as a liquid with a
prescribed surface tension: pairwise-force SPH (Tartakovsky & Meakin 2005;
Tartakovsky & Panchenko 2016 with the analytic σ integral; Whebell et al.
2024 with a resolution-independent quartic profile and the Laplace
calibration σ = 30.96 s), the Akinci 2013 cohesion + curvature + neighbour
deficiency scheme, the MPS potential force (Kondo 2007), many-body DPD
(Warren 2003; Arienti 2011 for threads), and the wet collision/wall rules
of spray codes (O'Rourke 1981, Ashgriz & Poo 1990, Mundo 1995, Bai &
Gosman 1995). The capillary-bridge DEM family (Willett 2000, Lian 1993,
Rabinovich 2005) is explicitly valid for V/R³ < 0.1 between solid grains
and is the wrong tool once the parcels are the liquid (7.14).

`cohesion_model = 2` implements the PF-SPH bond in the Whebell form inside
`elibm_ContactForce`: F = s H f(r/H), f(τ) = 1 + ατ² − 2(2+α)τ³ + (3+α)τ⁴,
α = −23.5, with r the centre distance (2 r_p + gap against a body), s
(`cohesion_strength`, N/m) and H (`cohesion_range`; 0 → H = d/0.275 so the
zero crossing sits at contact, reach 2.64 d beyond it). Only the attractive
branch is used; the spring-dashpot stays the repulsive core, and the wet
contact of 7.14 (`tangential_damping`, e 0.05) is kept. The search width
becomes d + 2.64 d = 91 µm for 25 µm parcels.

Calibration by static lattice sums (`scripts/pf_cohesion_calibration.py`,
d = 1, per unit s): max pair pull 3.04 s d; single-file chain tension at
contact 9.82 s d (π d σ/2 needs s = 0.160 σ); hex monolayer edge tension
46.7 s (2σ needs s = 0.043 σ); Whebell's 3D bulk σ = 31 s (s = 0.032 σ).
Sheet and bulk agree within 30 %, the single-file thread needs 4× more:
that spread is what Akinci's K_ij = 2ρ₀/(ρ_i + ρ_j) corrects, and it is the
next refinement if one s cannot serve both the thread and the disc.
`cases/pilobolus_launch/sap_jet_tuo_free0_hemi_pf` runs the free0_hemi
configuration with s = 0.04 σ = 2.9e-3 N/m (max pair pull 0.22 µN, parcel
acceleration 2.7e4 m/s²). Dynamic calibration tests still to run (any
machine, ppiclF-only or small nekRS box): Laplace pressure of a parcel
blob, Rayleigh–Plateau break-up time of a perturbed cylinder
(0.343⁻¹ √(ρR³/σ) ≈ 79 µs at R 37.5 µm), monolayer retraction against
Taylor–Culick √(2σ/ρh_eff).

### 7.16 Validation of the parcel cohesion models and a WCSPH reference (`tests/pf_validation`)

`tests/pf_validation/pfval.cpp` is a single-process particle-only driver
(OpenMP, cell list, no fluid) that calls the production
`elibm_ContactForce` from a case's `libppiclF.a` on every neighbour pair,
so the DEM parcel model is tested exactly as it runs. `sph.hpp` adds a
minimal weakly compressible SPH with the same Whebell pair force for
comparison. Build with `tests/pf_validation/build.sh`; suites
`run_all.sh` (DEM) and `run_sph.sh` (SPH); analysis `analyse.py`,
`sph_analyse.py`. Water targets: σ 0.072 N/m, ρ 1000, µ 1 mPa s.

**1. Stability of the explicit dashpot (affects the production cases).**
Densely packed parcels (fcc, 12 contacts) with kn 200, e 0.05:

| tangential damping | stable substep | unstable |
|---|---|---|
| 0 | ≤ 4e-8 s | 5e-8 s |
| 1.0 | ≤ 2.5e-8 s | 3e-8 s |

The bridge/no-bridge runs (5e-8, no tangential damping) sat at the edge
and stayed stable only because the parcels never packed densely. The
`_wet` and `_pf` cases (3.1e-8 with tangential damping 1) would blow up
once parcels pile on the face: their `substeps` is raised to 32
(1.56e-8).

**2. The DEM parcel model is a cohesive solid, not a liquid**
(`cohesion_model 2`, s = 0.04 σ, dt 2e-8):

| test | water | DEM parcels |
|---|---|---|
| core pressure of blobs R 6–12 d | 2σ/R = 460–880 Pa | −120 … +11 Pa (≈ 0) |
| prolate drop (ε 0.2) carved from the lattice | oscillates, T ≈ 400 µs | frozen for 1.5 ms (D/D₀ = 1.0001) |
| perturbed cylinder R 4 d, 1.5 d, single file | breaks in a few 100 µs | no change in 1.5 ms |
| monolayer sheet edge, contact spacing | Taylor–Culick 3.1 m/s | 0.02 d in 300 µs |
| monolayer sheet, spacing 1.6 d | 4.9 m/s | ≈ 1.1 m/s |
| 3-layer sheet edge | 1.8 m/s | 0.05 d in 300 µs |
| head-on collision R 3 d | coalesce We < ~20, separate above | coalesce up to We 471, splinter at 1309 |
| random cloud φ₀ 0.2 | compact sphere | porous aggregate φ 0.50, 7 contacts |

Hard spheres with a pair attraction at zero temperature have a finite
shear modulus: the packing holds any shape, capillary stresses never
yield it, and no Laplace pressure reaches the interior. The lattice-sum
surface energy of the potential is ~99 s (fcc; ≈ 4 σ at s = 0.04 σ), but
it acts only where the packing is driven (impact, stretching). What the
model can carry: momentum transfer, sticking/coalescence on impact,
tension of a stretched thread. What it cannot: the sheet holding at a
radius, retraction, ligament pinch-off, the 0.5 ms break-up of Video S3.

**3. WCSPH with the same pair force behaves as a liquid** (continuity
density, p = c₀²(ρ − ρ₀), Morris viscosity, Wendland C2 h = 1.3 dx, pair
force H = 4 dx, cubic lattice). Two lessons from getting it to run:
c₀ must be ~100 m/s (at 10 m/s the bulk cohesive stress compresses the
drop by ~100 %), and the density must be advanced with the positions
(drift step, half-step velocities), not in the velocity kicks — the
latter makes the drop's breathing mode grow at ~c₀/R even with σ = 0.

l = 2 oscillation of a R 150 µm drop (water: T 481 µs, damping 5ν/R² = 222/s):

| dx | R/dx | T | σ_eff | damping |
|---|---|---|---|---|
| 25 µm | 6 | 299 µs | 2.61 σ | 2840/s |
| 15 µm | 10 | 255 µs | 3.56 σ | 2490/s |
| 10 µm | 15 | 254 µs | 3.58 σ | 2790/s |

σ_eff is converged for R/dx ≥ 10: in this discretisation **σ = 110 s**
(not Whebell's 30.96 s, whose particle arrangement differs; the fcc
lattice-sum energy 99 s is within 10 %), so water needs s = σ/110. The
damping is ~10× the physical value (numerical dissipation at these
resolutions; water's Oh is ~0.01, so the capillary dynamics are still
inertial).

Rayleigh–Plateau, kR 0.7, ε 0.1 (expected break ≈ (ln 10 + 1.5)/ω at σ_eff):

| R | dx | R/dx | break | expected at 3.57 σ |
|---|---|---|---|---|
| 100 µm | 25 µm | 4 | 740 µs | ≈ 700 µs |
| 100 µm | 12.5 µm | 8 | 1025 µs | ≈ 700 µs |
| 37 µm (jet) | 12.5 µm | 3 | 225 µs | ≈ 156 µs |
| 38 µm (jet) | 7.5 µm | 5 | 260 µs | ≈ 156 µs |

Every cylinder breaks, but the break time is not converged: 1.0–1.5×
the σ_eff expectation, and at R 100 µm it grows with resolution (740 →
1025 µs; the water-σ expectation is ≈ 1300 µs). The large numerical
damping and the pair-force range H = 4 dx (as wide as the jet at the jet
scale) slow the growth. It still happens on the 200–500 µs scale of the
Video S3 ligaments. Figure: `docs/img/pf_sph_validation.png`.

**4. Applicability to the Pilobolus sap.** The DEM parcels (current
production) can stay as the momentum/impact carrier but cannot produce
the sheet physics; no retuning of kn, e, s or the rupture gap changes
that, because it is a solid. WCSPH can: drops, the jet and ligaments
(≥ 25 µm) need dx 7.5–12.5 µm, i.e. 2–10 × 10⁴ particles for 40 nL; the
1–7 µm film cannot be resolved (dx ~ 1 µm → 10⁷–10⁸ particles) and will
perforate at a thickness of ~dx, which may or may not mimic the observed
perforation at ~150 µs. Cost drivers: ~270 neighbours (H = 4 dx) and
c₀ ≥ 10 U_max (150–400 m/s for 15–40 m/s flows) → substep ≈ 6e-9 s at dx
7.5 µm, ~80 per nekRS step. Implementation in ppiclF is a single
neighbour pass per stage (continuity density needs only v and the
neighbours' stored ρ). The open physics question is the air coupling: an
SPH liquid is not a dilute point-particle phase, so the EL drag
projection does not apply to it. Suggested order: (A) standalone SPH of
the burst-disc + tether initial condition, no air, against the Video S3
metrics (r(t) saturating at 1.5 mm, lag, break-up at ~0.5 ms); (B) only
if (A) reproduces them, couple it to nekRS.

### 7.17 Validation protocol for the SPH sheet model (written before the runs, 2026-12-06)

Three stages, each with its acceptance criteria fixed here, before any of
the runs below was made. All runs use this implementation's calibration
scal = σ_eff / s = 110.5 (7.16), water (ρ 1000 kg/m³, σ 0.072 N/m,
μ 1e-3 Pa s), h = 1.3 dx, H = 4 dx. Code: `pfval sph_tc`, `sph_impact`,
`sph_disc` (`tests/pf_validation`).

**V1. Taylor–Culick retraction** (analytic, V = √(2σ/ρh), confirmed
experimentally by McEntee & Mysels 1969 and Pandit & Davidson 1990).
A flat sheet, periodic across, two free edges, h/dx = 2, 3, 4, 6, 8 at
dx 10 µm. Pass: the edge speed after the start-up transient is within
±10 % of V. Output: the smallest h/dx that passes, i.e. the thinnest
film this SPH can carry as a film.

**V2. Drop impact on a small target** (experiment: Vernay, Ramos &
Ligoure 2015, J. Fluid Mech. 772, 1412.3930 on arXiv; water,
d₀/d_target = 0.6, We 320–810: d_max/d₀ = √(We/19), maximum at
t/τ = 0.40 ± 0.01, τ = √(ρd₀³/6σ); measured d_max/d₀ = 6.11 at
We 810, d₀ 3.7 mm; Rozhkov et al. 2004 give K = 20; Wang & Bourouiba
2018 find t_max = 0.4 τ at d₀/d_target = 0.69). Free-slip disc target,
gravity on, d₀ 3.7 mm, We 410 (u₀ 2.8 m/s) and 810 (u₀ 4.0 m/s), d₀/dx
= 20, 30, 40. Pass: d_max/d₀ within ±15 % of √(We/19) and t_max/τ within
0.40 ± 0.05, with the trend in d₀/dx reported. This is the case that
matters: the experimental sheet is 26–39 µm thick at its maximum, i.e.
0.15–0.4 dx at these resolutions, the same under-resolution (film/dx
0.1–0.7) as the Pilobolus sheet at dx 10 µm.

**H. Pilobolus burst disc + tether** (hypothesis test against the
Video S3 metrics of 7.13, which also set part of the initial
condition, so it is a consistency test, not a validation). Sporangium:
rigid free-slip sphere, r 0.3 mm, prescribed +x at 10.7 m/s. Sap: a disc
of radius 0.3 mm directly behind it, volume V ∈ {10, 20, 40} nL, axial
velocity 10.7 m/s, radial velocity U_r r/a₀ with U_r = 40 m/s. Tether:
force σπd_t/2 (d_t 125 µm, 14 µN) toward the fixed vesicle, shared by the
particles within max(d_t/2, 1.5 dx) of the axis, on for the whole run. No
air, no gravity. dx 10 µm (7.5 µm if V2 shows a resolution trend).
Hypothesis supported if, for at least one V in the range, all three hold:
(1) rim radius saturates at 1.5 ± 0.3 mm, reached at 200 ± 100 µs, with
less than 20 % retraction before 450 µs; (2) sheet-centre lag behind the
sporangium 0.8 ± 0.4 mm at 440 µs; (3) the sheet breaks (connected
fraction of the liquid collapses) at 490 ± 150 µs. Ablations at the best
V: no surface tension (s = 0) and no tether, to say which physics
produces each metric. A prior estimate already says (2) may fail: 14 µN
on 20 µg gives Δv ≈ 0.3 m/s in 440 µs against the measured 2.4 m/s, so
air drag on the expanded sheet would be needed.

#### Results (2026-12-06): the SPH prototype fails V1 and V2; H not run

**V1 Taylor–Culick: fail at every thickness** (`docs/img/sph_validation_v1.png`,
`tests/pf_validation/val_analyse.py`). Edge speed after the start-up, dx 10 µm, c₀ 50 m/s:

| h/dx | V_TC (m/s) | SPH (m/s) | ratio |
|---|---|---|---|
| 2 | 2.68 | 1.74 | 0.65 |
| 3 | 2.19 | 1.19 | 0.55 |
| 4 | 1.90 | 0.96 | 0.51 |
| 6 | 1.55 | 0.73 | 0.47 |
| 8 | 1.34 | 0.72 | 0.54 |

The h/dx 2–4 retractions are straight lines over 15–40 h/V_TC, so this is
the steady speed, not a transient (h/dx 6–8 only reach 5–8 h/V_TC). Controls
at h/dx 4: c₀ 100 m/s gives 0.53, doubling σ gives 0.57 (relative to
√2 V_TC). The edge pulls with ≈ 0.3 σ while the same calibration gives σ
for the drop oscillation: the pair-force surface tension is not one
material constant but depends on the geometry (and on c₀). Not a
resolution effect: no trend toward 1 with h/dx.

**V2 drop on a small target: fail, all six runs diverge before t_max.**
We 410 and 810 at d₀/dx 20, 30, 40 end in SIGBUS (particles thrown off)
between 0.05 and 0.2 τ, before the maximum at 0.4 τ. Diagnostics
(We 810, d₀/dx 20): the peak acceleration sits at the sheet rim, not at the
target, and the density spreads to 0.74–1.1 ρ₀ by 0.1 τ. At these
resolutions the sheet is less than one particle thick (the experimental
26–39 µm against dx 92–185 µm); continuity density in a single-layer
sheet that is being stretched drops, the pressure goes negative, and the
sheet tears apart (tensile instability). This is the regime the Pilobolus
sheet would be in (film/dx 0.1–0.7).

**H not run.** The protocol made H conditional on a model that passes V1 and
V2: the rim radius and break-up both rest on the edge tension (V1) and on
an under-resolved sheet staying intact (V2), so H numbers from this model
could not support or refute the hypothesis. The earlier result stands
that the DEM parcels cannot do it either.

**Consequence.** Neither particle model (DEM parcels, this WCSPH) is
validated for the sap sheet. A thin-sheet method that passes V1/V2 is
needed before H means anything. The natural candidate is two-phase VOF
with adaptive refinement (Basilisk): Taylor–Culick and drop-on-target
sheets are standard cases for it, the 1–7 µm film is reachable with
local refinement, and the Pilobolus sheet is axisymmetric about the
flight axis, so a 2D-axisymmetric run with air (which the lag metric
needs anyway, see the estimate above) is cheap. Fixes inside SPH
(free-surface-aware CSF tension, δ-SPH, particle shifting) would still
leave the film at ≪ 1 particle.
