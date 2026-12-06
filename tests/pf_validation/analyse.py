#!/usr/bin/env python3
"""Analyse the particle-only cohesion validation suite (tests/pf_validation/run_all.sh).

  analyse.py <outdir> [--png docs/img/pf_validation.png] [--sigma 0.072] [--rho 1005] [--d 25e-6]

Prints the measured quantities against their analytic targets and draws one
figure with a panel per test.
"""
import argparse, os, re
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from scipy.optimize import curve_fit
from scipy.special import iv

ap = argparse.ArgumentParser()
ap.add_argument("out")
ap.add_argument("--png", default=None)
ap.add_argument("--sigma", type=float, default=0.072)
ap.add_argument("--rho", type=float, default=1005.0)
ap.add_argument("--d", type=float, default=25e-6)
A = ap.parse_args()
sig, rho, d = A.sigma, A.rho, A.d
vp = np.pi / 6 * d**3


def load(name):
    p = os.path.join(A.out, name)
    if not os.path.exists(p):
        return None, ""
    head = "".join(l for l in open(p) if l.startswith("#"))
    return np.genfromtxt(p, delimiter=",", names=True, comments="#"), head


def hval(head, key):
    m = re.search(rf"{key} ([-+0-9.eE]+)", head)
    return float(m.group(1)) if m else np.nan


res = {}
fig, ax = plt.subplots(2, 3, figsize=(15, 8.5))
ax = ax.ravel()

# 1 Laplace
s, _ = load("sphere.csv")
sig_L = np.nan
if s is not None:
    ok = np.isfinite(s["P_core"])
    x, y = 1 / s["R_geo"][ok], s["P_core"][ok]
    if ok.sum() >= 2:
        p = np.polyfit(x, y, 1)
        sig_L = p[0] / 2
        res["laplace_sigma"] = sig_L
        res["laplace_P0"] = p[1]
        ax[0].plot(x * 1e-3, y, "o", label="core virial pressure")
        xx = np.linspace(0, x.max() * 1.1, 50)
        ax[0].plot(xx * 1e-3, np.polyval(p, xx), "-", label=f"fit: $\\sigma$ = {sig_L:.3f} N/m = {sig_L/sig:.2f} $\\sigma_w$")
        ax[0].plot(xx * 1e-3, 2 * sig * xx, "k--", label="water 2$\\sigma$/R")
    ax[0].set_xlabel("1/R (1/mm)")
    ax[0].set_ylabel("P (Pa)")
    ax[0].set_title("Laplace: blobs R = 4-12 d")
    ax[0].legend(fontsize=8)
sig_eff = sig_L if np.isfinite(sig_L) else sig

# 2 drop oscillation
dr, head = load("drop.csv")
if dr is not None:
    t = dr["t"]
    D = dr["Gxx"] - 0.5 * (dr["Gyy"] + dr["Gzz"])
    n = hval(head, "n")
    R0 = hval(head, "R")
    Rg = np.sqrt((dr["Gxx"] + dr["Gyy"] + dr["Gzz"])[-1])
    Rgeo = np.sqrt(5 / 3) * Rg + d / 2
    phi = n * vp / (4 / 3 * np.pi * Rgeo**3)
    reff = rho * phi
    w_th = np.sqrt(8 * sig_eff / (reff * Rgeo**3))
    w_w = np.sqrt(8 * sig / (rho * Rgeo**3))  # water drop of the same size
    ax[1].plot(t * 1e3, D / D[0], label="model (G$_{xx}$-G$_\\perp$)/initial")
    tt = np.linspace(0, t.max(), 400)
    ax[1].plot(tt * 1e3, np.cos(w_th * tt), "k--", lw=0.8, label=f"Rayleigh, $\\sigma$ fit, $\\rho\\phi$: T = {2*np.pi/w_th*1e6:.0f} $\\mu$s")
    try:
        f = lambda t, a, w, lam, c: a * np.exp(-lam * t) * np.cos(w * t) + c
        p, _ = curve_fit(f, t, D / D[0], p0=[1, w_th, 1e3, 0], maxfev=20000)
        res["drop_period_us"] = 2 * np.pi / abs(p[1]) * 1e6
        res["drop_damping_1/s"] = p[2]
        res["drop_offset"] = p[3]
        ax[1].plot(t * 1e3, f(t, *p), "r:", label=f"fit: T = {2*np.pi/abs(p[1])*1e6:.0f} $\\mu$s, decay {p[2]:.0f}/s, offset {p[3]:.2f}")
    except Exception as e:
        res["drop_fit"] = str(e)
    res["drop_T_rayleigh_us"] = 2 * np.pi / w_th * 1e6
    res["drop_T_water_us"] = 2 * np.pi / w_w * 1e6
    res["drop_phi"] = phi
    res["drop_final_D/D0"] = D[-1] / D[0]
    ax[1].set_xlabel("t (ms)")
    ax[1].set_title(f"l = 2 drop oscillation, R = {Rgeo/d:.1f} d, $\\phi$ = {phi:.2f}")
    ax[1].legend(fontsize=7)


# 3 Rayleigh-Plateau
def rp_rate(kR, R, s_, r_):
    x = kR
    return np.sqrt(max(0.0, s_ / (r_ * R**3) * x * (1 - x * x) * iv(1, x) / iv(0, x)))


for name, c in (("rp_R4.csv", "C0"), ("rp_R1.5.csv", "C1"), ("rp_R0.5.csv", "C2")):
    r, head = load(name)
    if r is None:
        continue
    R0, kR, cut, Ta = hval(head, "R"), hval(head, "kR"), hval(head, "cut"), hval(head, "T_axial")
    n, Lz = hval(head, "n"), hval(head, "Lz")
    phi = 0.7405 if R0 > 0.75 * d else n * vp / (np.pi * (d / 2) ** 2 * Lz)
    Rgeo = np.sqrt(n * vp / (phi * np.pi * Lz))  # cloud radius at packing phi
    om = rp_rate(kR, Rgeo, sig_eff, rho * phi)
    br = r["maxgap"] > cut
    tb = r["t"][br][0] if br.any() else np.nan
    a = r["amp"] / r["amp"][0]
    ax[2].semilogy(r["t"] * 1e3, a, color=c, label=f"R = {R0/d:.1f} d: break {'%.0f us' % (tb*1e6) if np.isfinite(tb) else 'none'}")
    tt = r["t"][r["t"] < (tb if np.isfinite(tb) else r["t"].max())]
    ax[2].semilogy(tt * 1e3, np.cosh(om * tt), color=c, ls="--", lw=0.8)
    key = name[:-4]
    res[f"{key}_break_us"] = tb * 1e6
    res[f"{key}_omega_theory_1/s"] = om
    res[f"{key}_tbreak_theory_us"] = np.log(1 / 0.1) / om * 1e6 if om > 0 else np.nan
    res[f"{key}_T_axial_N"] = Ta
    res[f"{key}_T_target_pi_R_sigma"] = np.pi * Rgeo * sig_eff
    res[f"{key}_T_water_pi_R_sigma"] = np.pi * np.sqrt(n * vp / (np.pi * Lz)) * sig
ax[2].set_xlabel("t (ms)")
ax[2].set_ylabel("mode amplitude / initial")
ax[2].set_title("Rayleigh-Plateau, kR 0.7 (dashed: inviscid linear theory)")
ax[2].legend(fontsize=8)

# 4 sheet retraction
for name, c in (("sheet_mono.csv", "C0"), ("sheet_mono16.csv", "C1"), ("sheet_3l.csv", "C2")):
    sh, head = load(name)
    if sh is None:
        continue
    heff, uTC = hval(head, "h_eff"), hval(head, "uTC\\(sigma\\)")
    xr = sh["xmax"] - sh["xmax"][0]
    t = sh["t"]
    m = t > 0.3 * t.max()
    u = -np.polyfit(t[m], xr[m], 1)[0] if m.sum() > 3 else np.nan
    uTC_eff = uTC * np.sqrt(sig_eff / sig)
    ax[3].plot(t * 1e3, -xr * 1e3, color=c, label=f"{name[6:-4]}: h$_{{eff}}$ {heff*1e6:.1f} $\\mu$m, u {u:.2f} m/s (TC {uTC:.2f} water, {uTC_eff:.2f} fit)")
    ax[3].plot(t * 1e3, uTC * t * 1e3, color=c, ls="--", lw=0.8)
    res[f"{name[:-4]}_u"] = u
    res[f"{name[:-4]}_uTC_water"] = uTC
    res[f"{name[:-4]}_uTC_fit"] = uTC_eff
    res[f"{name[:-4]}_zspread_end_over_d"] = sh["zspread"][-1] / d
ax[3].set_xlabel("t (ms)")
ax[3].set_ylabel("edge retraction (mm)")
ax[3].set_title("free sheet edge (dashed: Taylor-Culick, water $\\sigma$)")
ax[3].legend(fontsize=7)

# 5 collisions
co, _ = load("collide.csv")
if co is not None:
    ax[4].semilogx(co["We"], co["clusters"], "o-")
    ax[4].axvspan(1, 20, color="g", alpha=0.1, label="water: coalescence (We < ~20)")
    ax[4].axvspan(20, 3000, color="r", alpha=0.08, label="water: reflexive separation")
    ax[4].set_xlabel("We = $\\rho$U$^2$D/$\\sigma$ (water $\\sigma$)")
    ax[4].set_ylabel("clusters after collision")
    ax[4].set_title("head-on drop collisions, R = 3 d")
    ax[4].legend(fontsize=8)
    res["collide"] = list(zip(co["We"].round(0), co["clusters"].astype(int), co["largest"].astype(int)))

# 6 cloud collapse
cl, head = load("cloud.csv")
if cl is not None:
    ax[5].plot(cl["t"] * 1e3, cl["phi_geo"], label="packing fraction (gyration ball)")
    ax[5].plot(cl["t"] * 1e3, cl["aspher"], label="asphericity")
    ax[5].plot(cl["t"] * 1e3, cl["coord"] / 12, label="contacts per parcel / 12")
    ax[5].set_xlabel("t (ms)")
    ax[5].set_title("random cloud ($\\phi_0$ 0.2) collapsing under cohesion")
    ax[5].legend(fontsize=8)
    res["cloud_phi_end"] = cl["phi_geo"][-1]
    res["cloud_aspher_end"] = cl["aspher"][-1]
    res["cloud_coord_end"] = cl["coord"][-1]

fig.tight_layout()
png = A.png or os.path.join(A.out, "pf_validation.png")
fig.savefig(png, dpi=130)
for k, v in res.items():
    print(f"{k:34s} {v}")
print("figure:", png)
