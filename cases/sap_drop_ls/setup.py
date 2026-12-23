"""Make a nekRS-LS run directory for a sporangium + sap drop in an air stream.

    python3 setup.py --shape sphere --d_um 282 --Re 100 --ratio 0.5            # flow case
    python3 setup.py --shape sphere --d_um 282 --Re 100 --ratio 0.5 --static   # gate 2: no flow

Re is the air Reynolds number rho_a U d / mu_a; the drop volume is ratio x the sporangium
volume (full sphere of d, or half of it for the hemisphere), placed on the downstream side
with contact radius ka x r_drop. The solver works in liquid units (see sapdrop.udf).
"""
import argparse, math, os

RHO_L, RHO_A, MU_L, MU_A, SIGMA = 1000.0, 1.2, 1.0e-3, 1.8e-5, 0.072

PAR = """userSections = tlsr, clsr, lvlset, casedata

[GENERAL]
polynomialOrder = {N}
stopAt = endTime
endTime = {t_end}
dt = targetCFL=0.5 + max={dt_max:.3e} + initial={dt_init:.3e}
timeStepper = tombo2
checkpointControl = simulationTime
checkpointInterval = {t_chk}
scalars = tls, cls

[MESH]
file = "body.re2"

[PROBLEMTYPE]
equation = navierStokes+variableViscosity

[FLUID VELOCITY]
# boundary IDs: 1 inlet, 2 outlet, 3 sides y, 4 sides z, 5 sporangium wall
boundaryTypeMap = udfDirichlet, zeroNeumann, zeroDirichletY/zeroNeumann, zeroDirichletZ/zeroNeumann, zeroDirichlet
regularization = svv+scalingCoeff=1.0+filterPower=4.0
residualTol = 1e-8

[FLUID PRESSURE]
residualTol = 1e-8

[SCALAR TLS]
# zeroNeumann on the wall = 90 deg contact angle (nekRS-LS has no wetting model)
boundaryTypeMap = udfDirichlet, zeroNeumann, zeroNeumann, zeroNeumann, zeroNeumann
transportCoeff = 1.0
diffusionCoeff = 1e-14
residualTol = 1e-10
regularization = svv+scalingCoeff=0.1+filterPower=2.0

[SCALAR CLS]
boundaryTypeMap = udfDirichlet, zeroNeumann, zeroNeumann, zeroNeumann, zeroNeumann
transportCoeff = 1.0
diffusionCoeff = 1e-14
residualTol = 1e-10
regularization = svv+scalingCoeff=0.1+filterPower=2.0

[TLSR]
solveFrequency = {f_tlsr:.3e}
regularization = svv+scalingCoeff=2.0+filterPower=6.0
residualTol = 1e-10

[CLSR]
solveFrequency = {f_clsr:.3e}
regularization = svv+scalingCoeff=2.0+filterPower=6.0
residualTol = 1e-10

[LVLSET]
# fixed eps = gate 1 w15 (1.5 x 0.2/N); the default uses the GLOBAL max element size, ~1.1 here
interfaceWidthValue = 0.06
farFieldFix = {ffix}

[CASEDATA]
# d = {d_um} um, air Re = {Re_a}, U = {U:.4g} m/s, air We = {We_a:.4g}, drop/sporangium volume = {ratio}
# capillary time sqrt(rho_l r_drop^3 / sigma) = {t_cap:.3g} d/U
re = {Re_l:.6g}
we = {We_l:.6g}
rho_ratio = {rr:.6g}
mu_ratio = {mr:.6g}
drop_r = {r_d:.6g}
drop_xc = {xc:.6g}
u_in = {uin}
t_ramp = {t_ramp}
s_far = 10.0
report_interval = 50
"""


def drop(shape, ratio, ka):
    R = 0.5
    if shape == 'sphere':
        r = R * ratio ** (1 / 3); a = ka * r
        return r, math.sqrt(R * R - a * a) + math.sqrt(r * r - a * a)
    r = R * (ratio / 2) ** (1 / 3); a = ka * r
    return r, math.sqrt(r * r - a * a)


if __name__ == '__main__':
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument('--shape', choices=['sphere', 'hemi'], default='sphere')
    p.add_argument('--d_um', type=float, default=282.0)
    p.add_argument('--Re', type=float, default=100.0, help='air Reynolds number')
    p.add_argument('--ratio', type=float, default=0.5, help='drop / sporangium volume')
    p.add_argument('--ka', type=float, default=0.55, help='contact radius / drop radius')
    p.add_argument('--N', type=int, default=5)
    p.add_argument('--static', action='store_true', help='no inflow (gate 2: drag must vanish)')
    p.add_argument('--no_farfield_fix', action='store_true')
    p.add_argument('--t_end', type=float, default=None)
    p.add_argument('--t_ramp', type=float, default=3.0)
    p.add_argument('--dx_min', type=float, default=0.04 * 0.0588, help='smallest GLL spacing (d units)')
    a = p.parse_args()
    d = a.d_um * 1e-6
    U = a.Re * MU_A / (RHO_A * d)
    Re_l, We_l = RHO_L * U * d / MU_L, RHO_L * U * U * d / SIGMA
    r_d, xc = drop(a.shape, a.ratio, a.ka)
    t_cap = math.sqrt(r_d ** 3 * We_l)
    dt_cap = math.sqrt(0.5 * a.dx_min ** 3 * We_l / (2 * math.pi))  # Brackbill, liquid units
    t_end = a.t_end or (5 * t_cap if a.static else 40.0)
    name = f"{a.shape}_d{a.d_um:g}_re{a.Re:g}_v{a.ratio:g}" + ('_static' if a.static else '')
    os.makedirs(name, exist_ok=True)
    with open(os.path.join(name, 'body.par'), 'w') as f:
        f.write(PAR.format(N=a.N, t_end=round(t_end, 2), dt_max=0.5 * dt_cap, dt_init=0.05 * dt_cap,
                           t_chk=round(t_end / 8, 2), f_tlsr=100 * 0.5 * dt_cap, f_clsr=10 * 0.5 * dt_cap, ffix='false' if a.no_farfield_fix else 'true',
                           d_um=a.d_um, Re_a=a.Re, U=U, We_a=RHO_A * U * U * d / SIGMA, ratio=a.ratio,
                           t_cap=t_cap, Re_l=Re_l, We_l=We_l, rr=RHO_L / RHO_A, mr=MU_L / MU_A, r_d=r_d,
                           xc=xc, uin=0.0 if a.static else 1.0, t_ramp=a.t_ramp))
    for src, dst in [(f'{a.shape}_ls.re2', 'body.re2'), ('sapdrop.udf', 'body.udf'),
                     ('sapdrop.oudf', 'sapdrop.oudf'), ('sapdrop.usr', 'body.usr')]:
        if os.path.lexists(os.path.join(name, dst)):
            os.remove(os.path.join(name, dst))
        os.symlink(os.path.join('..', src), os.path.join(name, dst))
    print(f"{name}: U {U:.3g} m/s, Re_l {Re_l:.4g}, We_l {We_l:.4g} (air We {RHO_A*U*U*d/SIGMA:.3g}), "
          f"drop r {r_d:.3f} d at x {xc:.3f}, t_cap {t_cap:.2f}, dt_max {0.5*dt_cap:.2e}, t_end {t_end:.1f}")
